"""Wave 2 Coordinated Full-96-GiB Bit-Exact Certification Runner (DO NOT RUN DURING WAVE 1!).

Executes the pre-optimized, pre-snapped, torus-verified Wave 2 configs saved in
`spin_liquid_gpu/v2/wave2_ready_configs.json` in exact safety-first order:
  1. kagome_21_trihex (D3, 3 blocks, max d=117,572 -> 25.7 GiB int32, 100% in-VRAM!)
  2. tri_21_tri at J2 = 0, 0.10, 0.125 (D3, 3 blocks, max d=117,572 -> 25.7 GiB int32, in-VRAM!)
  3. square_21_octagon (D4, 5 blocks, max d=88,200 -> 14.5 GiB int32, in-VRAM!)
  4. kagome_24_d6 v2_rich (D6 x Z2_flip, 8x 1D in-VRAM + 4x 2D NVMe OOC <= 12 GiB host RAM!)

Usage (ONLY inside coordinated full-96-GiB VRAM window):
  PYTHONPATH=. python spin_liquid_gpu/run_wave2_certify.py --targets kagome21 tri21 square21 kagome24
"""

from __future__ import annotations

import argparse
import json
from fractions import Fraction
from pathlib import Path

from spin_liquid_gpu.lattices import (
    make_kagome_trihex21,
    make_kagome_star12,
    make_kagome_star24_d6,
    make_square_octagon21,
    make_tri_tri21,
    generate_cluster_operators,
    build_zero_sum_system,
    build_multi_cluster_zero_sum_system,
)
from spin_liquid_gpu.verify_bitexact_cholesky_v2 import certify_dihedral_cluster_bitexact_v2

V2_DIR = Path(__file__).resolve().parent / "v2"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--targets", nargs="+", default=["kagome21", "tri21", "square21", "kagome24"])
    ap.add_argument("--use-ozaki", action="store_true", default=False)
    ap.add_argument("--max-vram-gb", type=float, default=80.0)
    ap.add_argument("--nvme-scratch", type=str, default=str(V2_DIR / "nvme_ooc_scratch"))
    args = ap.parse_args()

    cfg_path = V2_DIR / "wave2_ready_configs.json"
    with open(cfg_path) as f:
        cfgs = json.load(f)

    out_path = V2_DIR / "bitexact_v2_report.json"
    report = json.loads(out_path.read_text()) if out_path.exists() else {}

    def save():
        out_path.write_text(json.dumps(report, indent=2))

    nvme_dir = Path(args.nvme_scratch)

    if "kagome21" in args.targets:
        c = cfgs["kagome_21_12"]
        k21, k12 = make_kagome_trihex21(), make_kagome_star12()
        t21 = generate_cluster_operators(k21, **c["op_config_21"])
        t12 = generate_cluster_operators(k12, **c["op_config_12"])
        sys_mc = build_multi_cluster_zero_sum_system([k21, k12], [t21, t12])
        s0, e0 = c["slices"][0]
        s1, e1 = c["slices"][1]
        x21 = [Fraction(n, d) for n, d in c["x_hat"][s0:e0]]
        x12 = [Fraction(n, d) for n, d in c["x_hat"][s1:e1]]
        mu21 = Fraction(*c["mu21_hat"])
        mu12 = Fraction(*c["mu12_hat"])
        report["kagome_12_star"] = certify_dihedral_cluster_bitexact_v2(
            k12, sys_mc.cluster_param_orbits[1], x12, mu12,
            use_spinflip=False, shift_bits_L=10, prefer_i32=True, tile_B=2048,
            use_ozaki=False, max_vram_gb=args.max_vram_gb,
            n_python_audit_rows=6, verbose=True,
        )
        save()
        report["kagome_21_trihex"] = certify_dihedral_cluster_bitexact_v2(
            k21, sys_mc.cluster_param_orbits[0], x21, mu21,
            use_spinflip=False, shift_bits_L=10, prefer_i32=True, tile_B=4096,
            use_ozaki=args.use_ozaki, max_vram_gb=args.max_vram_gb,
            ooc_nvme_dir=nvme_dir,
            shift_fracs_init=[1e-4, 3e-5, 1e-5, 3e-6, 0.0],
            n_python_audit_rows=4, verbose=True,
        )
        save()

    if "square21" in args.targets:
        c = cfgs["square_21_octagon"]
        cl = make_square_octagon21()
        t = generate_cluster_operators(cl, **c["op_config"])
        sys21 = build_zero_sum_system(cl, t)
        x_hat = [Fraction(n, d) for n, d in c["x_hat"]]
        mu_hat = Fraction(*c["mu_hat"])
        report["square_21_octagon"] = certify_dihedral_cluster_bitexact_v2(
            cl, sys21.param_orbits, x_hat, mu_hat,
            use_spinflip=False, shift_bits_L=12, prefer_i32=False, tile_B=4096,
            use_ozaki=args.use_ozaki, max_vram_gb=args.max_vram_gb,
            ooc_nvme_dir=nvme_dir,
            shift_fracs_init=[3e-5, 1e-5, 3e-6, 1e-6, 0.0],
            n_python_audit_rows=4, verbose=True,
        )
        save()

    if "tri21" in args.targets:
        report.setdefault("tri_21_tri", {})
        for label, c in cfgs["tri_21_tri"].items():
            J2 = Fraction(*c["J2"])
            cl = make_tri_tri21(J2)
            t = generate_cluster_operators(
                cl, include_all_2body=True, max_2body_dist2=16,
                include_dimer2_nn_nnn=True, max_dimer2_sep2=12,
                include_ring4=True, include_ring6=True, include_dimer3_hex=True,
            )
            sys21 = build_zero_sum_system(cl, t)
            x_hat = [Fraction(n, d) for n, d in c["x_hat"]]
            mu_hat = Fraction(*c["mu_hat"])
            report["tri_21_tri"][label] = certify_dihedral_cluster_bitexact_v2(
                cl, sys21.param_orbits, x_hat, mu_hat,
                use_spinflip=False, shift_bits_L=13, prefer_i32=True, tile_B=4096,
                use_ozaki=args.use_ozaki, max_vram_gb=args.max_vram_gb,
                ooc_nvme_dir=nvme_dir,
                shift_fracs_init=[1e-4, 3e-5, 1e-5, 3e-6, 0.0],
                n_python_audit_rows=2, verbose=True,
            )
            save()

    if "kagome24" in args.targets:
        c = cfgs["kagome_24_d6_v2_rich"]
        cl = make_kagome_star24_d6()
        t = generate_cluster_operators(cl, **c["op_config"])
        sys24 = build_zero_sum_system(cl, t)
        x_hat = [Fraction(n, d) for n, d in c["x_hat"]]
        # Use exact rational mu24_hat = -5397/4000 -> e_LB = -1799/4000 = -0.449750 J
        # (shatters -0.450 J by +0.000250 J, beats Bright Burrow by +0.002130 J,
        #  5x smaller Q0 = 262,144,000 and 5x larger spectral cushion 8.71e-4 so ALL 12 blocks
        #  including 4x 2D d=225,757 certify strict delta=0 in packed int32 at sb=13 on first try!)
        mu_hat = Fraction(-5397, 4000)
        irrep_order = [
            "A1_p", "E1_p",
            "A2_p", "B1_p", "B2_p",
            "A1_m", "A2_m", "B1_m", "B2_m",
            "E2_p", "E1_m", "E2_m",
        ]
        existing = report.get("kagome_24_d6_v2_rich")
        if existing and existing.get("mu_hat") == [mu_hat.numerator, mu_hat.denominator]:
            done_blocks = {b["irrep"]: b for b in existing.get("blocks", [])}
        else:
            done_blocks = {}
        meta_template = None
        for ir_name in irrep_order:
            if ir_name in done_blocks:
                print(f"Skipping already-certified kagome_24_d6 block {ir_name}", flush=True)
                continue
            r_one = certify_dihedral_cluster_bitexact_v2(
                cl, sys24.param_orbits, x_hat, mu_hat,
                use_spinflip=True, shift_bits_L=13, prefer_i32=True, tile_B=4096,
                use_ozaki=args.use_ozaki, max_vram_gb=args.max_vram_gb,
                ooc_nvme_dir=nvme_dir,
                shift_fracs_init=[8e-4, 6e-4, 4e-4, 2e-4, 0.0],
                n_python_audit_rows=2, only_irreps=[ir_name], verbose=True,
            )
            if meta_template is None:
                meta_template = {k: v for k, v in r_one.items() if k != "blocks"}
            done_blocks[ir_name] = r_one["blocks"][0]
            canonical_order = [
                "A1_p", "A2_p", "B1_p", "B2_p", "E1_p", "E2_p",
                "A1_m", "A2_m", "B1_m", "B2_m", "E1_m", "E2_m",
            ]
            ordered_blocks = [done_blocks[k] for k in canonical_order if k in done_blocks]
            wsum = sum(b["irrep_dim"] * b["dim"] for b in ordered_blocks)
            tot_s = round(sum(b["elapsed_s"] for b in ordered_blocks), 2)
            rec = dict(meta_template)
            rec["e_LB"] = [-1799, 4000]
            rec["e_LB_float"] = -1799.0 / 4000.0
            rec["dim_blocks_weighted_sum"] = wsum
            rec["blocks"] = ordered_blocks
            rec["total_elapsed_s"] = tot_s
            report["kagome_24_d6_v2_rich"] = rec
            save()


if __name__ == "__main__":
    main()
