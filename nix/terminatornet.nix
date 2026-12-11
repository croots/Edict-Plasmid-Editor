# TerminatorNet (https://github.com/btjaden/TerminatorNet, MIT), a neural network that
# finds intrinsic transcription terminators in bacterial DNA, for the TerminatorNet
# plugin.
#
# Upstream is a folder of scripts rather than a package: TerminatorNet.py (the CLI)
# imports Features.py, Energy.py and Parameters.py from its own folder and loads the
# trained model from model.pkl. They are installed together in
# share/terminatornet, which the plugin imports from, and `terminatornet` runs the
# CLI with that model.
#
# The model was pickled with scikit-learn 1.1.2. Newer scikit-learn still loads it
# (an MLPClassifier and a StandardScaler, whose attributes haven't changed), with a
# version warning that the scripts silence.
{ pkgs }:
let
  inherit (pkgs) lib;

  python = pkgs.python3.withPackages (ps: [ ps.numpy ps.scipy ps.scikit-learn ]);

  terminatornet = pkgs.stdenvNoCC.mkDerivation {
    pname = "terminatornet";
    # No releases or tags: the commit the CLI reports as "Version 1.0".
    version = "1.0-unstable-2025-06-29";
    src = pkgs.fetchFromGitHub {
      owner = "btjaden";
      repo = "TerminatorNet";
      rev = "72180309545988dba63b8bd5db5d0b09bf4dba70";
      hash = "sha256-cjTTf6tW1Bldxr5fC4G04/l9eUFEQiUAgJS1DVFRD18=";
    };
    nativeBuildInputs = [ pkgs.makeWrapper ];
    # `-n` runs a multiprocessing pool whose workers read module globals set before the
    # pool starts, which only works when they are forked. Python 3.14 no longer forks
    # by default on Linux, so ask for it.
    postPatch = ''
      substituteInPlace TerminatorNet.py --replace-fail \
        "if __name__ == '__main__':" \
        "if __name__ == '__main__':
              import multiprocessing; multiprocessing.set_start_method('fork')"
    '';
    dontConfigure = true;
    dontBuild = true;
    installPhase = ''
      share=$out/share/terminatornet
      mkdir -p $share $out/bin
      cp TerminatorNet.py Features.py Energy.py Parameters.py model.pkl example.fa LICENSE $share/
      # The CLI only finds model.pkl in the working directory unless given -m.
      makeWrapper ${python}/bin/python $out/bin/terminatornet \
        --add-flags "$share/TerminatorNet.py -m $share/model.pkl"
    '';
    doInstallCheck = true;
    installCheckPhase = ''
      $out/bin/terminatornet -f $out/share/terminatornet/example.fa -n 2 | grep -q TERM_1
    '';
    meta = {
      description = "Identify intrinsic transcription terminators in bacterial genomic sequences";
      homepage = "https://github.com/btjaden/TerminatorNet";
      license = lib.licenses.mit;
      mainProgram = "terminatornet";
      platforms = lib.platforms.unix;
    };
  };
in
{
  inherit terminatornet;

  # The Python the plugin runs in: numpy, SciPy and scikit-learn, with
  # `terminatornet` on PATH so the plugin can find its scripts and model.
  env = pkgs.buildEnv {
    name = "terminatornet-env";
    paths = [ python terminatornet ];
  };
}
