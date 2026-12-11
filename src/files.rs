//! File operations behind the explorer: rename, move, duplicate, new folder, and
//! deleting to the trash. They act on disk only; the workspace follows the moved paths
//! in its open tabs.

use std::io;
use std::path::{Path, PathBuf};

use anyhow::{bail, Context as _, Result};

/// Check a name typed into the explorer: one path component, not `.` or `..`.
pub fn check_name(name: &str) -> Result<()> {
    if name.trim().is_empty() {
        bail!("A name is required");
    }
    if name == "." || name == ".." {
        bail!("\"{name}\" isn't a usable name");
    }
    if name.contains('/') || (cfg!(windows) && name.contains('\\')) {
        bail!("A name can't contain a slash");
    }
    if name.contains('\0') {
        bail!("A name can't contain a NUL character");
    }
    Ok(())
}

/// Rename `src` within its folder.
pub fn rename(src: &Path, new_name: &str) -> Result<PathBuf> {
    check_name(new_name)?;
    let dest = src.with_file_name(new_name);
    if dest == src {
        return Ok(dest);
    }
    // A case-only rename on a case-insensitive disk finds `dest` "existing": it's `src`.
    if dest.exists() && !same_file(src, &dest) {
        bail!("{} already exists", display_name(&dest));
    }
    std::fs::rename(src, &dest).with_context(|| format!("renaming {}", display_name(src)))?;
    Ok(dest)
}

/// Move `src` into the folder `dir`, keeping its name. Moving a folder into itself or
/// one of its own folders is refused, as is replacing something already there.
pub fn move_into(src: &Path, dir: &Path) -> Result<PathBuf> {
    if src.parent() == Some(dir) {
        return Ok(src.to_path_buf());
    }
    if dir.starts_with(src) {
        bail!("Can't move {} into itself", display_name(src));
    }
    let Some(name) = src.file_name() else { bail!("Can't move {}", src.display()) };
    let dest = dir.join(name);
    if dest.exists() {
        bail!("{} already has a {}", display_name(dir), name.to_string_lossy());
    }
    match std::fs::rename(src, &dest) {
        Ok(()) => Ok(dest),
        // Another disk: copy, then remove the original.
        Err(e) if is_cross_device(&e) => {
            copy_recursive(src, &dest).with_context(|| format!("copying {}", display_name(src)))?;
            remove(src)?;
            Ok(dest)
        }
        Err(e) => Err(e).with_context(|| format!("moving {}", display_name(src))),
    }
}

/// Copy `src` beside itself as "name copy.ext", "name copy 2.ext", ...
pub fn duplicate(src: &Path) -> Result<PathBuf> {
    let dir = src.parent().context("no parent folder")?;
    let dest = free_name(dir, &copy_stem(src), src.is_dir().then_some("").or_else(|| ext(src)));
    copy_recursive(src, &dest).with_context(|| format!("copying {}", display_name(src)))?;
    Ok(dest)
}

/// Make the folder `name` in `dir`.
pub fn new_folder(dir: &Path, name: &str) -> Result<PathBuf> {
    check_name(name)?;
    let dest = dir.join(name);
    if dest.exists() {
        bail!("{} already exists", display_name(&dest));
    }
    std::fs::create_dir(&dest).with_context(|| format!("creating {}", display_name(&dest)))?;
    Ok(dest)
}

/// Delete for good: no trash.
pub fn remove(path: &Path) -> Result<()> {
    let r = if path.is_dir() && !path.is_symlink() { std::fs::remove_dir_all(path) } else { std::fs::remove_file(path) };
    r.with_context(|| format!("deleting {}", display_name(path)))
}

/// Whether [`trash`] can work on this platform at all.
pub const HAS_TRASH: bool = cfg!(all(unix, not(target_os = "macos")));

/// Move `path` to the user's trash (the freedesktop.org spec: the home trash only).
/// Fails for a file on another disk; the caller can offer to delete it instead.
#[cfg(all(unix, not(target_os = "macos")))]
pub fn trash(path: &Path) -> Result<()> {
    let home = std::env::var_os("XDG_DATA_HOME")
        .filter(|d| !d.is_empty())
        .map(PathBuf::from)
        .or_else(|| std::env::var_os("HOME").map(|h| PathBuf::from(h).join(".local/share")))
        .context("no home folder to keep a trash in")?;
    let trash = home.join("Trash");
    let (files, info) = (trash.join("files"), trash.join("info"));
    std::fs::create_dir_all(&files).and_then(|_| std::fs::create_dir_all(&info)).context("creating the trash folder")?;
    let abs = std::path::absolute(path)?;
    let name = path.file_name().context("nothing to trash")?.to_string_lossy().into_owned();
    // Claim a name by creating its .trashinfo exclusively, as the spec asks.
    for i in 1.. {
        let candidate = if i == 1 { name.clone() } else { numbered(&name, i) };
        let info_path = info.join(format!("{candidate}.trashinfo"));
        let mut f = match std::fs::OpenOptions::new().write(true).create_new(true).open(&info_path) {
            Ok(f) => f,
            Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
            Err(e) => return Err(e).context("writing to the trash"),
        };
        if files.join(&candidate).symlink_metadata().is_ok() {
            drop(f);
            let _ = std::fs::remove_file(&info_path);
            continue;
        }
        use std::io::Write;
        let body = format!("[Trash Info]\nPath={}\nDeletionDate={}\n", percent_encode(&abs), deletion_date());
        if let Err(e) = f.write_all(body.as_bytes()) {
            let _ = std::fs::remove_file(&info_path);
            return Err(e).context("writing to the trash");
        }
        if let Err(e) = std::fs::rename(path, files.join(&candidate)) {
            let _ = std::fs::remove_file(&info_path);
            return Err(e).with_context(|| format!("moving {} to the trash", display_name(path)));
        }
        return Ok(());
    }
    unreachable!()
}

#[cfg(not(all(unix, not(target_os = "macos"))))]
pub fn trash(_path: &Path) -> Result<()> {
    bail!("this platform's trash isn't supported")
}

/// `path` with `from` (or anything under it) moved to `to`; `None` when it's elsewhere.
pub fn retarget(path: &Path, from: &Path, to: &Path) -> Option<PathBuf> {
    let rest = path.strip_prefix(from).ok()?;
    Some(if rest.as_os_str().is_empty() { to.to_path_buf() } else { to.join(rest) })
}

/// A path in `dir` named `stem` (with `.ext`), numbered "stem 2", "stem 3", ... to
/// avoid anything already there.
pub fn free_name(dir: &Path, stem: &str, ext: Option<&str>) -> PathBuf {
    let with_ext = |s: String| match ext {
        Some(e) if !e.is_empty() => format!("{s}.{e}"),
        _ => s,
    };
    for i in 1.. {
        let p = dir.join(with_ext(if i == 1 { stem.to_string() } else { format!("{stem} {i}") }));
        if p.symlink_metadata().is_err() {
            return p;
        }
    }
    unreachable!()
}

pub fn display_name(path: &Path) -> String {
    path.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_else(|| path.display().to_string())
}

fn ext(path: &Path) -> Option<&str> {
    path.extension().and_then(|e| e.to_str())
}

fn copy_stem(path: &Path) -> String {
    let stem = if path.is_dir() { path.file_name() } else { path.file_stem() };
    format!("{} copy", stem.map(|s| s.to_string_lossy().into_owned()).unwrap_or_default())
}

/// "name 2.ext" from "name.ext".
#[cfg_attr(not(all(unix, not(target_os = "macos"))), allow(dead_code))]
fn numbered(name: &str, i: usize) -> String {
    match name.rsplit_once('.') {
        Some((stem, ext)) if !stem.is_empty() => format!("{stem} {i}.{ext}"),
        _ => format!("{name} {i}"),
    }
}

fn copy_recursive(src: &Path, dest: &Path) -> io::Result<()> {
    let meta = src.symlink_metadata()?;
    if meta.is_dir() {
        std::fs::create_dir(dest)?;
        for entry in std::fs::read_dir(src)? {
            let entry = entry?;
            copy_recursive(&entry.path(), &dest.join(entry.file_name()))?;
        }
        Ok(())
    } else if meta.file_type().is_symlink() {
        #[cfg(unix)]
        return std::os::unix::fs::symlink(std::fs::read_link(src)?, dest);
        #[cfg(not(unix))]
        return std::fs::copy(src, dest).map(|_| ());
    } else {
        std::fs::copy(src, dest).map(|_| ())
    }
}

fn same_file(a: &Path, b: &Path) -> bool {
    match (a.canonicalize(), b.canonicalize()) {
        (Ok(a), Ok(b)) => a == b,
        _ => false,
    }
}

fn is_cross_device(e: &io::Error) -> bool {
    e.kind() == io::ErrorKind::CrossesDevices
}

/// RFC 2396 escaping for the trashinfo Path key: everything but unreserved bytes and `/`.
#[cfg_attr(not(all(unix, not(target_os = "macos"))), allow(dead_code))]
fn percent_encode(path: &Path) -> String {
    #[cfg(unix)]
    let bytes = std::os::unix::ffi::OsStrExt::as_bytes(path.as_os_str()).to_vec();
    #[cfg(not(unix))]
    let bytes = path.to_string_lossy().into_owned().into_bytes();
    let mut out = String::with_capacity(bytes.len());
    for b in bytes {
        if b.is_ascii_alphanumeric() || b"/-_.~".contains(&b) {
            out.push(b as char);
        } else {
            out.push_str(&format!("%{b:02X}"));
        }
    }
    out
}

/// Local time as YYYY-MM-DDThh:mm:ss, as trashinfo wants.
#[cfg(all(unix, not(target_os = "macos")))]
fn deletion_date() -> String {
    let secs = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0, |d| d.as_secs()) as libc::time_t;
    let mut tm: libc::tm = unsafe { std::mem::zeroed() };
    // SAFETY: localtime_r writes only into `tm`, which outlives the call.
    if unsafe { libc::localtime_r(&secs, &mut tm) }.is_null() {
        let (y, m, d) = crate::blast::civil_from_days(secs as i64 / 86_400);
        let s = secs as i64 % 86_400;
        return format!("{y:04}-{m:02}-{d:02}T{:02}:{:02}:{:02}", s / 3600, s / 60 % 60, s % 60);
    }
    format!("{:04}-{:02}-{:02}T{:02}:{:02}:{:02}", tm.tm_year + 1900, tm.tm_mon + 1, tm.tm_mday, tm.tm_hour, tm.tm_min, tm.tm_sec)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn scratch(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("edict-files-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    #[test]
    fn names() {
        assert!(check_name("pUC19.gb").is_ok());
        assert!(check_name("").is_err());
        assert!(check_name("  ").is_err());
        assert!(check_name("..").is_err());
        assert!(check_name("a/b").is_err());
    }

    #[test]
    fn rename_refuses_to_overwrite() {
        let d = scratch("rename");
        std::fs::write(d.join("a.gb"), "a").unwrap();
        std::fs::write(d.join("b.gb"), "b").unwrap();
        assert!(rename(&d.join("a.gb"), "b.gb").is_err());
        let c = rename(&d.join("a.gb"), "c.gb").unwrap();
        assert_eq!(c, d.join("c.gb"));
        assert_eq!(std::fs::read_to_string(&c).unwrap(), "a");
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn move_into_folders() {
        let d = scratch("move");
        std::fs::create_dir_all(d.join("x/y")).unwrap();
        std::fs::create_dir(d.join("z")).unwrap();
        std::fs::write(d.join("a.gb"), "a").unwrap();
        // Into itself or below it.
        assert!(move_into(&d.join("x"), &d.join("x")).is_err());
        assert!(move_into(&d.join("x"), &d.join("x/y")).is_err());
        // Same folder: nothing to do.
        assert_eq!(move_into(&d.join("a.gb"), &d).unwrap(), d.join("a.gb"));
        let moved = move_into(&d.join("a.gb"), &d.join("x/y")).unwrap();
        assert_eq!(moved, d.join("x/y/a.gb"));
        assert!(!d.join("a.gb").exists());
        // A clash is refused.
        std::fs::write(d.join("z/a.gb"), "other").unwrap();
        assert!(move_into(&moved, &d.join("z")).is_err());
        let x = move_into(&d.join("x"), &d.join("z")).unwrap();
        assert!(x.join("y/a.gb").exists());
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn duplicates_are_numbered() {
        let d = scratch("dup");
        std::fs::write(d.join("p.gb"), "p").unwrap();
        assert_eq!(duplicate(&d.join("p.gb")).unwrap(), d.join("p copy.gb"));
        assert_eq!(duplicate(&d.join("p.gb")).unwrap(), d.join("p copy 2.gb"));
        std::fs::create_dir(d.join("f")).unwrap();
        std::fs::write(d.join("f/q.fa"), ">q\nA\n").unwrap();
        let f = duplicate(&d.join("f")).unwrap();
        assert_eq!(f, d.join("f copy"));
        assert!(f.join("q.fa").exists());
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn retargets_paths_under_a_move() {
        let (from, to) = (Path::new("/r/a"), Path::new("/r/b/a"));
        assert_eq!(retarget(Path::new("/r/a"), from, to), Some(to.to_path_buf()));
        assert_eq!(retarget(Path::new("/r/a/x.gb"), from, to), Some(PathBuf::from("/r/b/a/x.gb")));
        assert_eq!(retarget(Path::new("/r/ab.gb"), from, to), None);
    }

    #[test]
    fn numbering() {
        assert_eq!(numbered("a.gb", 2), "a 2.gb");
        assert_eq!(numbered(".hidden", 2), ".hidden 2");
        assert_eq!(numbered("dir", 3), "dir 3");
        assert_eq!(percent_encode(Path::new("/a b/ü.gb")), "/a%20b/%C3%BC.gb");
    }

    #[cfg(all(unix, not(target_os = "macos")))]
    #[test]
    fn trash_writes_info() {
        let d = scratch("trash");
        let data = d.join("data");
        std::fs::create_dir(&data).unwrap();
        std::fs::write(d.join("gone.gb"), "x").unwrap();
        // Point the trash into the scratch folder; tests in this module don't read it.
        // SAFETY: no other test in this binary reads XDG_DATA_HOME.
        unsafe { std::env::set_var("XDG_DATA_HOME", &data) };
        trash(&d.join("gone.gb")).unwrap();
        assert!(!d.join("gone.gb").exists());
        assert!(data.join("Trash/files/gone.gb").exists());
        let info = std::fs::read_to_string(data.join("Trash/info/gone.gb.trashinfo")).unwrap();
        assert!(info.starts_with("[Trash Info]\nPath=/"));
        assert!(info.contains("DeletionDate="));
        std::fs::write(d.join("gone.gb"), "y").unwrap();
        trash(&d.join("gone.gb")).unwrap();
        assert!(data.join("Trash/files/gone 2.gb").exists());
        std::fs::remove_dir_all(&d).unwrap();
    }
}
