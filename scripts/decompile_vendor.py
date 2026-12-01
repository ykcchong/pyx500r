"""Inventory and decompile local managed artifacts without filename assumptions.

All generated output belongs outside the source repository. Uses Mono for
metadata inspection and ILSpyCmd for C# decompilation; neither is a production
dependency of pyx500r. No original DLL is modified or reconstructed.
"""

import argparse
import json
import shutil
import subprocess
import tempfile
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--artifact-root", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--ilspy", default="ilspycmd")
    parser.add_argument(
        "--assemblies",
        nargs="+",
        default=[
            "Clearcore2.SignalProcessing",
            "Clearcore2.NumericalCore",
            "Clearcore2.MathDataClasses",
            "Clearcore2.SignalFinder",
        ],
    )
    parser.add_argument("--inventory-only", action="store_true")
    args = parser.parse_args()
    root, output = args.artifact_root.resolve(), args.output_dir.resolve()
    repo = Path(__file__).resolve().parents[1]
    if output == repo or repo in output.parents:
        parser.error("Keep generated proprietary output outside this source repository")
    output.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="pyx500r-inventory-") as temp:
        exe = Path(temp) / "VendorInventory.exe"
        subprocess.run(
            [
                "mcs",
                "-r:System.Web.Extensions",
                f"-out:{exe}",
                str(repo / "tests/vendor/VendorInventory.cs"),
            ],
            check=True,
        )
        inventory = json.loads(
            subprocess.check_output(["mono", str(exe), str(root), str(output)])
        )
    (output / "inventory.json").write_text(
        json.dumps(inventory, indent=2), encoding="utf-8"
    )
    chosen = {}
    for record in sorted(
        inventory, key=lambda r: tuple(map(int, r["version"].split("."))), reverse=True
    ):
        chosen.setdefault(record["name"].casefold(), record)
    references = output / "references"
    references.mkdir(exist_ok=True)
    for record in chosen.values():
        link = references / (record["name"] + ".dll")
        if link.is_symlink():
            link.unlink()
        elif link.exists():
            raise FileExistsError(f"Refusing to replace a non-symlink: {link}")
        link.symlink_to(record["path"])
    print(
        f"Inventoried {len(inventory)} files, {len(chosen)} assembly identities",
        flush=True,
    )
    if args.inventory_only:
        return
    decompiler = shutil.which(args.ilspy) or args.ilspy
    for name in args.assemblies:
        record = chosen.get(name.casefold())
        if record is None:
            print(f"{name}: absent", flush=True)
            continue
        destination = output / name
        subprocess.run(
            [
                decompiler,
                "-p",
                "-o",
                str(destination),
                "-r",
                str(references),
                record["path"],
            ],
            check=True,
        )
        print(
            f"{name}: {len(list(destination.rglob('*.cs')))} source files", flush=True
        )


if __name__ == "__main__":
    main()
