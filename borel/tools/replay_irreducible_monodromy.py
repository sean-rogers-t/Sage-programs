"""Replay exact checks cited by IRREDUCIBLE_MONODROMY_CLASSIFICATION.md.

From borel use PYTHONPATH=src python3 tools/replay_irreducible_monodromy.py
with Sage and SymPy installed. Read the saved witnesses without regenerating them.
Use --full for the extended exceptional certificates. The optional cache
keys each success on its command, local Python imports and saved witnesses.
Omit --cache for a clean replay after any change of environment.
"""
import argparse
import ast
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
TOOLS = ROOT / "tools"
CHECKS = """
audit_a3_regular.py
audit_a3_singular_vertices.py
audit_a3_singular_weights.py
audit_ade_path.py
audit_b_tensor_negative.py
audit_bc3_adjacent_last.py
audit_bc3_endpoints.py
audit_bc3_middle.py
audit_bc3_regular.py
audit_bc3_singular_vertices.py
audit_binary_return.py
audit_character_block_trace.py
audit_d_escape_scales.py
audit_d_spinor_transfer.py
audit_e6_peak.py
audit_e7_axis_moments.py
audit_e7_peak.py
audit_e8_axis_moments.py
audit_e8_peak.py
audit_exceptional_dominance.py
audit_exceptional_minimal_monodromy.py
audit_exceptional_minimal_return.py
audit_exceptional_order.py
audit_exterior_ridge.py
audit_f4_axis.py
audit_f4_classification.py
audit_f4_classification_gauss.py
audit_f4_classification_orthogonal.py
audit_f4_classification_support.py
audit_f4_classification_three_sines.py
audit_f4_classification_two_signs.py
audit_f4_degree_gap.py
audit_f4_dual_review.py
audit_f4_fundamental.py
audit_f4_joint_review.py
audit_f4_late_pole.py
audit_f4_mixed_fresh.py
audit_f4_mixed_fresh_middle.py
audit_f4_mixed_fresh_one_end.py
audit_f4_mixed_fresh_optional.py
audit_f4_moving_hessian.py
audit_f4_partial_bases.py
audit_f4_partial_bases_orthogonal.py
audit_f4_polar.py
audit_f4_polar_jets.py
audit_f4_polar_rows.py
audit_f4_polar_stationary.py
audit_f4_polar_walls.py
audit_f4_ray_review.py
audit_f4_short_product.py
audit_f4_single_face.py
audit_f4_single_rays.py
audit_f4_single_rays_inner.py
audit_f4_strict_review.py
audit_f4_three_node.py
audit_face_nondegeneracy.py
audit_half_spin_branch_line.py
audit_hook_escape.py
audit_joint_intermediate.py
audit_low_rank_joint.py
audit_mixed_schur.py
audit_rank_three_singular.py
audit_rank_two_vertex.py
audit_real_oddness.py
audit_reciprocal_jacobian.py
audit_regular_a3.py
audit_regular_ade.py
audit_regular_alternating.py
audit_rho_alcoves.py
audit_rho_multiple.py
audit_signed_branch.py
audit_signed_exterior.py
audit_signed_hooks.py
audit_signed_partition_geometry.py
audit_signed_plane_parity.py
audit_signed_stable.py
audit_spin_germ.py
audit_spin_minuscule_independent.py
audit_spin_plane_pins.py
audit_stable_schur.py
audit_stretched_determinants.py
audit_symmetric_power_monodromy.py
audit_type_a_hooks.py
audit_wall_d4.py
audit_wall_f4_middle.py
audit_wall_f4_one_end.py
audit_wall_four_active.py
audit_wall_larger.py
check_a1_irreducible_monodromy.py
check_a_strict_alternate_angular_review.py
check_a_strict_alternate_binary.py
check_a_strict_alternate_cubic_review.py
check_a_strict_alternate_jets.py
check_a_strict_alternate_radial_null.py
check_a_strict_alternate_radial_trace.py
check_a_strict_alternate_singular.py
check_a_strict_angular_pins.py
check_a_strict_change.py
check_a_strict_change_equal.py
check_a_strict_change_legendre.py
check_a_strict_change_means.py
check_a_strict_change_pin.py
check_a_strict_contact.py
check_a_strict_contact_cycle_factor.py
check_a_strict_contact_radial.py
check_a_strict_contact_rankone.py
check_a_strict_contact_stationary.py
check_a_strict_cycles.py
check_a_strict_deform_anchor.py
check_a_strict_deform_angular.py
check_a_strict_deform_block.py
check_a_strict_deform_drift.py
check_a_strict_deform_early.py
check_a_strict_deform_grid.py
check_a_strict_deform_height.py
check_a_strict_deform_meeting.py
check_a_strict_deform_moments.py
check_a_strict_deform_omitted.py
check_a_strict_deform_pin.py
check_a_strict_deform_review.py
check_a_strict_deform_tie.py
check_a_strict_lift.py
check_a_strict_lift_ends.py
check_a_strict_lift_family.py
check_a_strict_lift_polar.py
check_a_strict_mixed_radial.py
check_a_strict_omitted.py
check_a_strict_parity_angular.py
check_a_strict_parity_contact_review.py
check_a_strict_parity_cubic.py
check_a_strict_parity_cycles.py
check_a_strict_parity_four.py
check_a_strict_parity_infinity.py
check_a_strict_parity_newton.py
check_a_strict_parity_rectangles.py
check_a_strict_parity_residue.py
check_a_strict_pinned_cycles.py
check_a_strict_quartic.py
check_a_strict_radial_zeros.py
check_a_strict_route_cycles.py
check_a_strict_route_moment.py
check_a_strict_route_projected.py
check_a_strict_second_singleton.py
check_a_strict_second_square.py
check_a_strict_second_transfer.py
check_a_strict_selfdual.py
check_a_strict_transverse.py
check_a_wall_center.py
check_a_wall_complex.py
check_a_wall_exterior.py
check_a_wall_five.py
check_a_wall_interval_width.py
check_a_wall_jet.py
check_a_wall_jet_identity.py
check_a_wall_odd.py
check_a_wall_products.py
check_a_wall_quartic.py
check_a_wall_real.py
check_a_wall_signs.py
check_a_wall_six.py
check_a_wall_size.py
check_a_wall_size_more.py
check_a_wall_transfer.py
check_a_wall_width.py
check_adjacent_active_single_fold.py
check_adjoint_specialization.py
check_b16_character_return.py
check_bc3_last_node.py
check_bc3_middle_node.py
check_bc_blue_cube.py
check_bc_special_end.py
check_boundary_euler_rotations.py
check_cartan_square_rotations.py
check_chain_single_fold.py
check_degree_deficit.py
check_delta27_specialization.py
check_e6_all_affine.py
check_e6_all_affine_review.py
check_e6_all_branch.py
check_e6_all_branch_review.py
check_e6_all_branch_touch.py
check_e6_all_coset_review.py
check_e6_all_cubic.py
check_e6_all_cycle.py
check_e6_all_edges.py
check_e6_all_finite_review.py
check_e6_all_free.py
check_e6_all_free_angles.py
check_e6_all_free_raw.py
check_e6_all_free_review.py
check_e6_all_full_folds.py
check_e6_all_global_review.py
check_e6_all_growth_review.py
check_e6_all_hessian.py
check_e6_all_isogenies_review.py
check_e6_all_joint.py
check_e6_all_lie_review.py
check_e6_all_marking.py
check_e6_all_minimum.py
check_e6_all_outer.py
check_e6_all_outer_review.py
check_e6_all_path_review.py
check_e6_all_pencils_review.py
check_e6_all_plane.py
check_e6_all_plane_degree.py
check_e6_all_plane_degree_review.py
check_e6_all_power_review.py
check_e6_all_rigidity_review.py
check_e6_all_sharp.py
check_e6_all_sieve.py
check_e6_all_sieve_alternate.py
check_e6_all_sieve_review.py
check_e6_all_sign_audit.py
check_e6_all_sign_orbits.py
check_e6_all_sign_orbits_review.py
check_e6_all_skew.py
check_e6_all_spectral.py
check_e6_all_touch.py
check_e6_all_vertex.py
check_e6_all_vertex_pencil.py
check_e6_all_vertex_review.py
check_e6_axis_moments.py
check_e6_axis_rays.py
check_e6_axis_session.py
check_e6_branch_geometry_session.py
check_e6_cubic_coordinates.py
check_e6_disconnected_faces.py
check_e6_full_volume.py
check_e6_height_rule.py
check_e6_joint_branch.py
check_e6_odd_stretch.py
check_e6_parity_chambers.py
check_e6_regular_audit.py
check_e6_rotation_density.py
check_e6_shifted_height_rule.py
check_e6_signed_session.py
check_e6_stretch_totals.py
check_e6_total_audit.py
check_e6_total_session.py
check_e78_full_volume.py
check_e7_all_angles.py
check_e7_all_branch.py
check_e7_all_branch_review.py
check_e7_all_branch_spin.py
check_e7_all_branch_spin_review.py
check_e7_all_d6.py
check_e7_all_d6_review.py
check_e7_all_dual.py
check_e7_all_dual_review.py
check_e7_all_edges.py
check_e7_all_edges_review.py
check_e7_all_finite.py
check_e7_all_finite_review.py
check_e7_all_gonality_review.py
check_e7_all_half_spin.py
check_e7_all_height_review.py
check_e7_all_isogenies_a3.py
check_e7_all_isogenies_parity.py
check_e7_all_isogenies_parity_review.py
check_e7_all_isogenies_review.py
check_e7_all_isogenies_rho.py
check_e7_all_isogenies_sign.py
check_e7_all_lifts.py
check_e7_all_local.py
check_e7_all_local_a2.py
check_e7_all_local_a3.py
check_e7_all_local_a4.py
check_e7_all_local_d.py
check_e7_all_local_d_review.py
check_e7_all_local_interior.py
check_e7_all_local_lines.py
check_e7_all_local_pieri.py
check_e7_all_local_projection.py
check_e7_all_local_projection_review.py
check_e7_all_local_spin.py
check_e7_all_local_two_functions.py
check_e7_all_marking_paths.py
check_e7_all_minimum.py
check_e7_all_minimum_review.py
check_e7_all_outer.py
check_e7_all_path.py
check_e7_all_path_review.py
check_e7_all_pencils_review.py
check_e7_all_rectangle.py
check_e7_all_scalars_review.py
check_e7_all_sieve.py
check_e7_all_sieve_review.py
check_e7_all_sign_degree.py
check_e7_all_sign_degree_review.py
check_e7_all_signs_review.py
check_e7_all_skew.py
check_e7_all_skew_review.py
check_e7_all_vertex.py
check_e7_all_vertex_pencil.py
check_e7_all_vertex_review.py
check_e7_regular_audit.py
check_e7_signed_plane.py
check_e8_all_3875.py
check_e8_all_3875_review.py
check_e8_all_angles_review.py
check_e8_all_axis_contact.py
check_e8_all_branch.py
check_e8_all_branch_review.py
check_e8_all_competitor.py
check_e8_all_competitor_jets_review.py
check_e8_all_competitor_quartic.py
check_e8_all_competitor_quartic_review.py
check_e8_all_contact.py
check_e8_all_contact_planes.py
check_e8_all_contact_planes_review.py
check_e8_all_contact_review.py
check_e8_all_contact_triple.py
check_e8_all_contact_vertex.py
check_e8_all_d7_lengths.py
check_e8_all_d7_lengths_bounds.py
check_e8_all_d7_lengths_bounds_review.py
check_e8_all_d7_lengths_families.py
check_e8_all_d7_lengths_jets.py
check_e8_all_d7_lengths_review.py
check_e8_all_d7_zeros.py
check_e8_all_edges.py
check_e8_all_edges_review.py
check_e8_all_ends.py
check_e8_all_ends_review.py
check_e8_all_general_volume.py
check_e8_all_gonality.py
check_e8_all_marking.py
check_e8_all_minimum.py
check_e8_all_minimum_review.py
check_e8_all_minuscule.py
check_e8_all_minuscule_review.py
check_e8_all_moments.py
check_e8_all_moments_review.py
check_e8_all_odd_polar.py
check_e8_all_odd_quartic.py
check_e8_all_outer.py
check_e8_all_path.py
check_e8_all_path_review.py
check_e8_all_phase_axis.py
check_e8_all_polytope.py
check_e8_all_polytope_review.py
check_e8_all_quartic.py
check_e8_all_quartic_review.py
check_e8_all_rigidity.py
check_e8_all_root_ray.py
check_e8_all_root_ray_review.py
check_e8_all_second.py
check_e8_all_second_angular.py
check_e8_all_second_review.py
check_e8_all_sieve.py
check_e8_all_sieve_alternate.py
check_e8_all_sieve_review.py
check_e8_all_sign_degree.py
check_e8_all_sign_degree_angular.py
check_e8_all_sign_degree_review.py
check_e8_all_vertex.py
check_e8_all_vertex_pencil.py
check_e8_all_vertex_review.py
check_e8_e7_pin.py
check_e8_scale_independent.py
check_e8_scale_session.py
check_e8_weyl_parity.py
check_exceptional_minimal_monodromy.py
check_exceptional_specialization.py
check_exceptional_volume_independent.py
check_exterior_angular_audit.py
check_f4_affine_rigidity.py
check_f4_binomial_sign.py
check_f4_frequencies.py
check_f4_fundamental.py
check_f4_gauss_count.py
check_f4_height_reduction.py
check_f4_joint_branch.py
check_f4_middle_exact.py
check_f4_middle_germs.py
check_f4_mixed_finite.py
check_f4_mixed_finite_independent.py
check_f4_mixed_geometry.py
check_f4_mixed_geometry_audit.py
check_f4_mixed_triangle.py
check_f4_mixed_upper.py
check_f4_mixed_upper_alternative.py
check_f4_mixed_upper_freudenthal.py
check_f4_mixed_upper_lower_control.py
check_f4_mixed_upper_separated.py
check_f4_mixed_upper_sign.py
check_f4_mixed_vertex.py
check_f4_nonzero_rows.py
check_f4_one_end_exact.py
check_f4_ordered_genus.py
check_f4_orthogonal_support.py
check_f4_path_product.py
check_f4_support_degree.py
check_f4_torus_lifts.py
check_f4_unrestricted.py
check_first_layer_transfer.py
check_fixed_degree_residues.py
check_fixed_euler_rotations.py
check_integer_mixed_plane.py
check_invariant_line_audit.py
check_inverse_point_statistics.py
check_low_genus_inverse.py
check_multi_active_single_fold.py
check_newton_pin.py
check_odd_cyclic_realization.py
check_one_chain_single_fold.py
check_ordered_log_audit.py
check_paired_a_return.py
check_polar_rotation_test.py
check_prescribed_cubic_audit.py
check_pure_stretch_first_loss.py
check_rank_two_singular.py
check_regular_small_degree_bounds.py
check_shifted_trace_audit.py
check_signed_column_degrees.py
check_signed_column_inertia.py
check_signed_column_recursion.py
check_signed_degree_lifts.py
check_signed_end_column.py
check_signed_joint.py
check_signed_quartic_euler.py
check_signed_symmetric_audit.py
check_signed_transfer.py
check_simple_vertex_basis.py
check_single_fold_review.py
check_single_fold_root_planes.py
check_spin_minuscule.py
check_spin_quarter_turns.py
check_spin_singleton_alternant.py
check_stretch_all_levels.py
check_stretch_degree_congruence.py
check_stretch_quasipolynomial.py
check_stretched_cubic.py
check_stretched_e8_cubics.py
check_stretched_e8_five.py
check_stretched_e8_five_alternants.py
check_stretched_e8_seven.py
check_stretched_e8_spin.py
check_stretched_exceptional.py
check_stretched_separation_audit.py
check_transverse_stretch_degrees.py
check_two_leaves_single_fold.py
check_two_primary_total.py
check_unbounded_central_total.py
check_wall_det_e6_ray_parity.py
check_wall_det_end_rays.py
check_wall_det_internal.py
check_wall_e6_joint.py
check_wall_e7_joint.py
check_wall_e7_last_ray.py
check_wall_e8_joint.py
check_wall_e_review.py
check_wall_effective.py
check_wall_f4_binomial_exact.py
check_wall_f4_joint.py
check_wall_f4_joint_all.py
check_wall_f4_middle.py
check_wall_f4_mod.py
check_wall_f4_one_end.py
check_wall_f4_phase.py
check_wall_f4_phase_review.py
check_wall_f4_review.py
check_wall_f4_smoothing.py
check_wall_f4_three.py
check_wall_f4_three_review.py
check_wall_f4_transition.py
check_wall_field_chord.py
check_wall_field_chord_sage.py
check_wall_field_edges.py
check_wall_field_five.py
check_wall_field_five_sage.py
check_wall_field_four.py
check_wall_field_four_sage.py
check_wall_field_interior.py
check_wall_field_interior_sage.py
check_wall_field_path.py
check_wall_field_pencil.py
check_wall_field_sage.py
check_wall_field_three_cert.py
check_wall_field_three_sage.py
check_wall_field_two.py
check_wall_fold_compact.py
check_wall_fold_e6_selfdual.py
check_wall_fold_e7_bounds.py
check_wall_fold_e7_small.py
check_wall_fold_e8_axis.py
check_wall_fold_e_internal_audit.py
check_wall_fold_f4.py
check_wall_fold_f4_end.py
check_wall_fold_f4_inner.py
check_wall_fold_fundamental.py
check_wall_four_sieve.py
check_wall_fourth.py
check_wall_geometry.py
check_wall_homogeneous.py
check_wall_homogeneous_sage.py
check_wall_pencil_criterion.py
check_wall_prefix.py
check_wall_tails.py
check_wall_three_active.py
check_wall_two_sage.py
check_weight_moment_audit.py
check_weight_moment_rotations.py
check_weyl_line_genus.py
check_weyl_second_genus.py
""".split()


def sha(p):
    return hashlib.sha256(p.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-j", type=int, default=2)
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("only", nargs="*")
    args = parser.parse_args()
    names = args.only or CHECKS
    if set(names) - set(CHECKS):
        parser.error("unknown check")
    witnesses = sorted([*TOOLS.glob("face_c3_*.json"),
                        TOOLS / "half_spin_branch_line_d5.json",
                        *(TOOLS / "spin_minuscule_witnesses").glob("*.json")])
    def inputs(s):
        seen = set(witnesses)
        queue = [TOOLS / s]
        while queue:
            p = queue.pop()
            if p in seen:
                continue
            seen.add(p)
            for node in ast.walk(ast.parse(p.read_text(encoding="utf-8-sig"))):
                mods = ([a.name for a in node.names] if isinstance(node,ast.Import)
                        else [node.module or ""] if isinstance(node,ast.ImportFrom) else [])
                for mod in mods:
                    for base in (TOOLS,ROOT/"src"):
                        f = base.joinpath(*mod.split("."))
                        queue.extend(q for q in (f.with_suffix(".py"),f/"__init__.py") if q.is_file())
        return {p.relative_to(ROOT).as_posix(): sha(p) for p in sorted(seen)}

    local = {s:inputs(s) for s in names}
    hashes = {k:v for d in local.values() for k,v in d.items()}
    env = dict(os.environ, PYTHONPATH=os.pathsep.join([str(ROOT/"src"),str(TOOLS),os.environ.get("PYTHONPATH","")]),
               OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", PYTHONOPTIMIZE="")
    if args.cache:
        args.cache.mkdir(parents=True, exist_ok=True)

    def run(s):
        command = ["sage", "-python", "tools/" + s]
        if args.full and s in ("check_stretched_e8_five_alternants.py","check_stretched_exceptional.py"):
            command.append("--full")
        if args.full and s == "check_e78_full_volume.py":
            command.append("--slow")
        if args.full and s == "check_polar_rotation_test.py":
            command.append("--polytopes")
        if args.full and s == "check_e7_all_finite_review.py":
            command.append("--full")
        if args.full and s == "check_e6_rotation_density.py":
            command.append("--polyhedra")
        if args.full and s == "check_fixed_degree_residues.py":
            command.append("--resultants")
        if args.full and s == "check_pure_stretch_first_loss.py":
            command.append("--graphs")
        if args.full and s in ("check_wall_det_end_rays.py", "check_wall_det_internal.py"):
            command.append("--ambient")
        if args.full and s == "check_wall_fold_f4.py":
            command.append("--independent")
        if s == "check_wall_prefix.py":
            command.extend(["-j","4"])
        key = hashlib.sha256(json.dumps([command,local[s]],sort_keys=True).encode()).hexdigest()
        path = args.cache / (key + "-" + s + ".json") if args.cache else None
        if path and path.exists():
            return json.loads(path.read_text())
        print("running", s, file=sys.stderr, flush=True)
        p = subprocess.run(command, env=env, cwd=ROOT,
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        rec = dict(command=command, exit=p.returncode, tail=p.stdout.strip()[-350:])
        print("finished", s, p.returncode, file=sys.stderr, flush=True)
        if p.returncode:
            print(p.stdout[-2000:], file=sys.stderr)
        elif path:
            path.write_text(json.dumps(rec))
        return rec

    with ThreadPoolExecutor(max_workers=args.j) as pool:
        runs = list(pool.map(run, names))
    ok = all(r["exit"] == 0 for r in runs)
    if any(inputs(s)!=local[s] for s in names):
        raise RuntimeError("inputs changed during replay, rerun")
    result = dict(scope="Listed commands and saved witnesses. Prose proofs require separate review.",
                  result="PASS" if ok else "FAIL", inputs=hashes, runs=runs)
    out = json.dumps(result, indent=2) + "\n"
    if args.out:
        args.out.write_text(out)
    else:
        print(out, end="")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
