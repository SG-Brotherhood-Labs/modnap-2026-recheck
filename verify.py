#!/usr/bin/env python3
"""Download the pinned MODNAP files and reproduce the two reported PyMOL RMSDs."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
from urllib.request import Request, urlopen

import pymol
from pymol import cmd

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
COMMIT = "fb2bee90fa95b3e27f9009feff1bd059f2460f91"
ROOT = f"https://raw.githubusercontent.com/mcshanlab/Fu-et-al_MODNAP_2026/{COMMIT}/"
FILES = {
    "0c_6zw3_model.cif": ("MODNAP/MODNAP_AF3_models/0C/6ZW3/af_output/0c_6zw3/0c_6zw3_model.cif",
                          "0bca622c9d6b747a564d78f897ba4f4d2a5231f33b4834539940cd1cfb350ecc"),
    "0C_6ZW3.pdb": ("MODNAP/MODNAP/0C/6ZW3/0C_6ZW3.pdb",
                     "6104af97bff4ff2a611a2ac0676659e4968e8201ab97910d50d4975b73da9b27"),
    "5iu_3bsu_model.cif": ("MODNAP/MODNAP_AF3_models/5IU/3BSU/af_output/5iu_3bsu/5iu_3bsu_model.cif",
                            "9efc8dc51e4bf02709c7d1f1833b70fb43af8c28d3cbfc9c1aed95035d779f46"),
    "5IU_3BSU.pdb": ("MODNAP/MODNAP/5IU/3BSU/5IU_3BSU.pdb",
                     "376f83500a7005b0fa3dcb880dedb2cf812aaea11a76166ac7b264076d29bff5"),
}
EXPECTED = [
    ("0C", "6ZW3", "0c_6zw3_model.cif", "0C_6ZW3.pdb", 4.8991475105285645, 266, 7.946345806121826, 338),
    ("5IU", "3BSU", "5iu_3bsu_model.cif", "5IU_3BSU.pdb", 18.83562660217285, 1638, 19.82017707824707, 1687),
]


def ensure_input(name: str) -> Path:
    DATA.mkdir(exist_ok=True)
    path = DATA / name
    rel, expected = FILES[name]
    if not path.exists():
        print(f"downloading {name}")
        req = Request(ROOT + rel, headers={"User-Agent": "SG-Brotherhood-Labs/1.0"})
        path.write_bytes(urlopen(req, timeout=120).read())
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if digest != expected:
        raise SystemExit(f"SHA-256 mismatch for {name}: {digest} != {expected}")
    return path


def main() -> None:
    paths = {name: ensure_input(name) for name in FILES}
    pymol.finish_launching(["pymol", "-cq"])
    for ccd, pdb, model, ref, rmsd, n_atoms, raw_rmsd, raw_atoms in EXPECTED:
        cmd.reinitialize()
        cmd.load(str(paths[ref]), "ref_obj")
        cmd.load(str(paths[model]), "pred_obj")
        aln = cmd.align("pred_obj", "ref_obj")
        # PyMOL 3.x returns: refined RMSD, refined atom count, cycles,
        #                     raw RMSD, raw atom count, alignment score, residues
        print(f"{ccd} {pdb}: refined={aln[0]:.6f} A n={aln[1]} "
              f"raw={aln[3]:.6f} A n={aln[4]}")
        if abs(aln[0] - rmsd) > 5e-6 or aln[1] != n_atoms:
            raise SystemExit(f"refined RMSD/count mismatch for {ccd} {pdb}")
        if abs(aln[3] - raw_rmsd) > 5e-7 or aln[4] != raw_atoms:
            raise SystemExit(f"raw RMSD/count mismatch for {ccd} {pdb}")
    print("REPRODUCED")


if __name__ == "__main__":
    main()
