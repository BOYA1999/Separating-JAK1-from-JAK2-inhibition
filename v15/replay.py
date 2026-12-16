"""Run the extended JAK analysis using repository code and separately supplied inputs."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from zipfile import BadZipFile, ZipFile

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
INPUTS = json.loads((HERE / "inputs.json").read_text(encoding="utf-8"))
STEPS = (
    "prepare.py",
    "external_endpoints.py",
    "validate.py",
    "checks/check_patents.py",
    "checks/verify_roles.py",
    "coverage/compare.py",
    "coverage/verify_and_stress.py",
    "systems/analyse.py",
    "systems/verify.py",
    "figure.py",
)
HELPERS = ("coverage/rebuild_graph.py", "systems/extract.py")
BASELINE = ("jak_endpoints.py", "source_curation.py")


def load_inputs(source):
    """Read only manifest members. Stage no code or previously computed results from the ZIP."""
    data = {}
    try:
        if source.is_dir():
            for name in INPUTS:
                data[name] = (source / name).read_bytes()
        else:
            with ZipFile(source) as archive:
                for name in INPUTS:
                    data[name] = archive.read(name)
    except (OSError, KeyError, BadZipFile) as exc:
        raise SystemExit(f"Cannot read {source}. Supply ESM_4.zip or its extracted root. {exc}") from exc
    for name, expected in INPUTS.items():
        if hashlib.sha256(data[name]).hexdigest() != expected:
            raise SystemExit(f"Input checksum mismatch: {name}")
    print(f"Verified {len(data)} inputs using SHA-256.", flush=True)
    return data


def stage(work, data):
    for name, payload in data.items():
        target = work / name
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(payload)
    for name in STEPS + HELPERS:
        target = work / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(HERE / name, target)
    core = work / "coverage/v14/code"
    core.mkdir(parents=True, exist_ok=True)
    for name in BASELINE:
        shutil.copyfile(REPO / "code" / name, core / name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True, help="ESM_4.zip or its extracted root")
    parser.add_argument("--out", type=Path, help="A new directory. Default: a fresh folder in runs/")
    parser.add_argument("--check-only", action="store_true", help="Verify input hashes and exit")
    parser.add_argument("--graphs", action="store_true", help="Rebuild external matched pairs with mmpdb")
    args = parser.parse_args()
    data = load_inputs(args.source.expanduser().resolve())
    if args.check_only:
        return
    if not __debug__:
        parser.error("Run without -O so that the scientific checks are enabled.")
    if args.graphs and not shutil.which("mmpdb"):
        parser.error("Install v15/requirements.txt and activate that environment to use --graphs.")
    if args.out:
        work = args.out.expanduser().resolve()
        if work.exists():
            parser.error(f"Output already exists: {work}. Choose a new directory or omit --out.")
        work.mkdir(parents=True)
    else:
        runs = REPO / "runs"
        runs.mkdir(exist_ok=True)
        work = Path(tempfile.mkdtemp(prefix="v15-", dir=runs))
    print(f"Run directory: {work}", flush=True)
    stage(work, data)
    env = dict(os.environ, PYTHONIOENCODING="utf-8", MPLBACKEND="Agg",
               PYTHONDONTWRITEBYTECODE="1", SKIP_FRAGMENT="0" if args.graphs else "1")
    env.pop("PYTHONOPTIMIZE", None)
    for name in STEPS:
        script = work / name
        print(f"Running {name}", flush=True)
        subprocess.run([sys.executable, "-B", script.name], cwd=script.parent, env=env, check=True)
    print(f"PASS. Analysis, independent checks and Figure 7 completed in {work}")


if __name__ == "__main__":
    main()

