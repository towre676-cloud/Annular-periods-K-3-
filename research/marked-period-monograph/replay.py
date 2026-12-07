#!/usr/bin/env python3
"""Recompute the paper's archived JSON certificates and compare the parsed values."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
CASES = [
    ("verify_rank_seven.py", "rank_seven"),
    ("verify_gluing.py", "gluing_exact"),
    ("verify_scalar.py", "scalar_operator"),
    ("verify_local_types.py", "local_types"),
    ("verify_direct_jordan.py", "direct_jordan"),
    ("verify_extended_local_types.py","extended_local_types"),
    ("verify_group_geometry.py", "group_geometry"),
    ("verify_rank_twelve.py", "rank_twelve", "--jordan", "certificates/local_types.json"),
    ("verify_signed_contour.py", "signed_contour_exact"),
    ("verify_physical_lattice.py", "physical_lattice_exact"),
    ("verify_physical_hecke.py", "physical_hecke_exact"),
    ("verify_physical_prism.py", "physical_prism"),
    ("verify_neighboring_threshold.py", "neighboring_threshold"),
    ("verify_regulated_line.py", "regulated_line_exact"),
    ("verify_physical_bridge.py", "physical_bridge_exact"),
    ("verify_congruences.py", "congruences"),
    ("verify_pure_radical.py", "pure_radical"),
    ("verify_sunrise_cusp.py", "sunrise_cusp"),
    ("verify_eta_transport.py", "eta_transport"),
    ("verify_marked_anchor.py", "marked_anchor"),
    ("verify_hankel_lattices.py", "hankel_lattices"),
    ("verify_integral_order.py", "integral_order"),
    ("verify_first_congruence.py", "first_congruence"),
    ("verify_small_conductors.py", "small_conductors"),
    ("verify_mixed_moduli.py", "mixed_moduli"),
    ("verify_reciprocal_bridge.py", "reciprocal_bridge"),
    ("verify_middle_local.py", "middle_local"),
    ("verify_fiber_ranks.py", "fiber_ranks"),
    ("verify_parabolic_lattices.py", "parabolic_lattices_receipt"),
    ("verify_moment_tower.py", "moment_tower_exact"),
    ("enclose_moment_values.py", "moment_enclosures"),
    ("verify_cartier_lift.py", "cartier_lifts"),
    ("verify_weight_groups.py", "weight_groups"),
    ("verify_cyclic_marking.py", "cyclic_marking"),
    ("verify_resonant_weights.py", "resonant_weights"),
    ("verify_cyclic_euler.py", "cyclic_euler"),
    ("verify_spectral_pcurvature.py", "spectral_pcurvature"),
    ("verify_elliptic_surface.py", "elliptic_surface_certificate"),
    ("verify_torsion_specializations.py", "torsion_specializations"),
    ("verify_torsion_galois.py", "torsion_galois"),
    ("verify_joint_torsion.py", "joint_torsion"),
    ("verify_eta_k3.py", "eta_k3_exact"),
    ("verify_eta_discriminant.py", "eta_discriminant"),
    ("verify_eta_transcendental.py", "eta_transcendental_receipt"),
    ("verify_modular_deformation.py", "modular_deformation_receipt"),
    ("verify_kummer_partner.py", "kummer_partner_receipt"),
    ("enclose_k3_period.py", "k3_period_receipt"),
    ("verify_rank_eleven_pcurvature.py", "rank_eleven_pcurvature"),
]
SURVEYS = [
    ("fourth_7_to_83", "polynomial", 7, 83, "original"),
    ("fourth_through_701", "fourth", 89, 701, "original"),
    ("fourth_709_to_2477", "fourth", 709, 2477, "original"),
    ("special_strata_through_2477", "roots", 7, 2477, "original"),
    ("special_strata_2483_to_12500", "roots", 2483, 12500, "original"),
    ("fourth_467_triangular", "fourth", 467, 467, "triangular"),
    ("roots_467_triangular", "roots", 467, 467, "triangular"),
]
INHERITED = {
    "rank-three-elliptic-character": ["verify_rank3.py", "verify_relative_section.py",
                                      "verify_hurwitz_meridians.py", "certify_meridians.py"],
    "rank-four-kummer-elliptic": ["verify_logarithmic_abel.py", "verify_weighted_braids.py",
                                   "verify_integral_lattice.py", "verify_monodromy_index.py",
                                   "enclose_rank_four.py"],
}


def run(case):
    script, receipt, *args = case
    command = [sys.executable, script, *args]
    process = subprocess.run(command, cwd=HERE, text=True, capture_output=True, env={**os.environ, "PYTHONDONTWRITEBYTECODE":"1"})
    if process.returncode:
        return (script, False, process.stderr[-2200:] or process.stdout[-2200:])
    try:
        got = json.loads(process.stdout)
        expected = json.loads((HERE/"certificates"/(receipt+".json")).read_text())
    except (OSError, ValueError) as exc:
        return (script, False, str(exc))
    if got != expected:
        keys = [k for k in set(got).union(expected) if got.get(k) != expected.get(k)] if isinstance(got,dict) and isinstance(expected,dict) else []
        return (script, False, "Published and recomputed receipts differ. " + ", ".join(sorted(keys)))
    return (script, True, "")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--inherited", action="store_true", help="Also execute the nine frozen predecessor checks")
    parser.add_argument("--survey", action="store_true", help="Recompute the extended prime-by-prime records")
    parser.add_argument("--transport", action="store_true", help="Repeat the independent 440-bit eleven-state Taylor transport")
    args = parser.parse_args()
    if not __debug__ or args.jobs < 1:
        parser.error("Use positive job count and enable Python assertions.")
    failures = []
    with ThreadPoolExecutor(max_workers=args.jobs) as executor:
        for script, passed, detail in executor.map(run, CASES):
            print(("PASS" if passed else "FAIL"), script, flush=True)
            if not passed:
                failures.append((script,detail))
    if args.inherited:
        for directory, scripts in INHERITED.items():
            for script in scripts:
                proc = subprocess.run([sys.executable, script], cwd=HERE.parent/directory, capture_output=True, text=True,
                                      env={**os.environ,"PYTHONDONTWRITEBYTECODE":"1"})
                print(("PASS" if not proc.returncode else "FAIL"), directory+"/"+script, flush=True)
                if proc.returncode:
                    failures.append((script,proc.stderr[-2200:]))
    additional = []
    if args.transport:
        additional.append(("transport_hankel.py", "full_hankel"))
    if args.survey:
        for receipt, mode, lo, hi, gauge in SURVEYS:
            additional.append(("verify_curvature_strata.py", receipt, "--mode", mode,
                               "--lower", str(lo), "--upper", str(hi), "--gauge", gauge,
                               "--jobs", str(args.jobs)))
    for case in additional:
        script, passed, detail = run(case)
        print(("PASS" if passed else "FAIL"), case[1], flush=True)
        if not passed:
            failures.append((case[1], detail))
    for script, detail in failures:
        print(script, detail, file=sys.stderr)
    return int(bool(failures))


if __name__ == "__main__":
    sys.exit(main())
