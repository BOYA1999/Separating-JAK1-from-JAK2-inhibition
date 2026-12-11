"""Validate, or import and validate, the separately supplied frozen input archive."""
import argparse,hashlib,json,shutil
from pathlib import Path
ROOT=Path(__file__).resolve().parent

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source",type=Path,help="Unpacked archive/project root containing data/")
    args=parser.parse_args()
    files=json.loads((ROOT/"input_manifest.json").read_text())["files"]
    # Validate the entire source before importing any files.
    source=args.source.resolve() if args.source else ROOT
    for item in files:
        path=source/item["path"]
        if not path.is_file():
            raise SystemExit(f"Missing frozen input: {path}. Supply --source with the unpacked input archive.")
        digest=hashlib.sha256(path.read_bytes()).hexdigest()
        if digest!=item["sha256"]:
            raise SystemExit(f"Input checksum mismatch: {path}")
    if source!=ROOT:
        for item in files:
            destination=ROOT/item["path"]
            destination.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(source/item["path"],destination)
    print(f"Validated {len(files)} frozen input files.")

if __name__=="__main__":
    main()
