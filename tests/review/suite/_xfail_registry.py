"""Reproducers of REVIEW_02 (audit/20261117) that fail on HEAD afc2ae3.

Measured 2026-11-26 on a clean export of HEAD: 84 failing reproducers
(review suite 86 failed / 120 passed on Windows; the two extra reds, O-61 and
O-42, are environmental and are fixed in Phase 42, H-1 and H-4).

Each entry is applied by conftest.py as xfail(strict=True, reason=<finding>):
when a fix makes the reproducer pass, the run turns red until the entry is
removed here (no silent closure).  Remove an entry only in the commit that
fixes the finding, and update audit/20261117/TRACKER.csv.
"""

REPRODUCERS = {
    "test_R01_exterior_eta.py::test_exterior_demand_reports_eta_above_one": "R-1",
    "test_R02_exterior_eta_monotone.py::test_exterior_eta_is_monotone_in_the_exceedance": "R-2",
    "test_R03_aci_nominal_strength.py::test_aci_beam_above_phi_mn_is_not_verified": "R-3",
    "test_R03_aci_nominal_strength.py::test_aci_column_above_phi_pn_max_is_not_verified": "R-3",
    "test_R06_eta2d_available.py::test_eta_2d_at_n_minus_1500": "R-6",
    "test_R07_eta2d_origin_outside.py::test_inside_demand_has_eta_2d_below_one": "R-7",
    "test_R09_rheology_defaults.py::test_loss_model_key_is_mandatory[RH]": "R-9",
    "test_R09_rheology_defaults.py::test_loss_model_key_is_mandatory[cement_class]": "R-9",
    "test_R09_rheology_defaults.py::test_loss_model_key_is_mandatory[chi]": "R-9",
    "test_R09_rheology_defaults.py::test_loss_model_key_is_mandatory[relaxation_reduction]": "R-9",
    "test_R10_tabulated_yaml.py::test_tabulated_material_loads": "R-10",
    "test_R11_steel_hardening_ec2.py::test_inclined_branch_stress_at_eps_ud": "R-11",
    "test_R12_hull_fills_concavity_3d.py::test_demand_above_attained_moment_is_not_verified": "R-12",
    "test_R14_sls_after_grout.py::test_concrete_keeps_its_precompression_after_grouting": "R-14",
    "test_R14_sls_after_grout.py::test_tendon_stress_unchanged_by_grouting": "R-14",
    "test_R15_grout_eps_init.py::test_later_tendons_match_hand[P2]": "R-15",
    "test_R15_grout_eps_init.py::test_later_tendons_match_hand[P3]": "R-15",
    "test_R16_cast_datum_modulus.py::test_topping_stress_with_declared_modulus[30000.0]": "R-16",
    "test_R16_cast_datum_modulus.py::test_topping_stress_with_declared_modulus[45000.0]": "R-16",
    "test_R16_cast_datum_modulus.py::test_reported_field_balances_the_external_demand[30000.0]": "R-16",
    "test_R16_cast_datum_modulus.py::test_reported_field_balances_the_external_demand[45000.0]": "R-16",
    "test_R18_jacked_force.py::test_external_force_at_jacked_point": "R-18",
    "test_R19_driver_bonded_stiffness.py::test_loss_of_bonded_tendon_not_above_unbonded_loss": "R-19",
    "test_R19_driver_bonded_stiffness.py::test_driver_matches_hand_with_bonded_stiffness": "R-19",
    "test_R20_interval_sigma_c.py::test_creep_inducing_stress_is_the_statical_one": "R-20",
    "test_R20_interval_sigma_c.py::test_loss_matches_eq_5_46": "R-20",
    "test_R21_retrofit_prestress.py::test_existing_tendon_reads_its_declared_stress": "R-21",
    "test_R21_retrofit_prestress.py::test_existing_concrete_stress": "R-21",
    "test_R21_retrofit_prestress.py::test_state_after_new_jack": "R-21",
    "test_R22_sls_cracking.py::test_yaml_route_does_not_report_an_uncracked_state_as_verified": "R-22",
    "test_R23_state_after_interval.py::test_tendon_stress_in_the_stored_state_equals_the_loss_trace": "R-23",
    "test_R24_attained_plain_concrete.py::test_attained_moment_reaches_the_ultimate_state": "R-24",
    "test_R26_R29_mchi_analyze.py::test_R26_ultimate_curvature_and_ductility_reported_at_N0": "R-26",
    "test_R26_R29_mchi_analyze.py::test_R29_ultimate_moment_is_the_moment_at_the_strain_limit": "R-29",
    "test_R26_R29_mchi_analyze.py::test_R27_cracked_state_within_strain_limits_is_not_flagged": "R-27",
    "test_R26_R29_mchi_analyze.py::test_R27_on_demand_eta_of_an_interior_demand": "R-27",
    "test_R28_steel_zone_tension.py::test_steel_zone_tension_capacity": "R-28",
    "test_R28_steel_zone_tension.py::test_steel_zone_bending_capacity": "R-28",
    "test_R30_R33_tables_and_inputs.py::test_R30_S235_between_16_and_40_mm": "R-30",
    "test_R30_R33_tables_and_inputs.py::test_R30_tensile_strength_at_3_mm": "R-30",
    "test_R30_R33_tables_and_inputs.py::test_R33_generic_shape_without_mesh_size_is_refused": "R-33",
    "test_R37_R45_pass6.py::test_R37_banded_slice_is_not_outside_the_reference_contour": "R-37",
    "test_R37_R45_pass6.py::test_R38_analyze_applies_the_history_of_an_anchored_combination": "R-38",
    "test_R37_R45_pass6.py::test_R39_removing_loaded_bars_does_not_unload_the_section": "R-39",
    "test_R37_R45_pass6.py::test_R41_unloaded_section_has_zero_utilisation": "R-41",
    "test_R37_R45_pass6.py::test_R42_gamma_P_keyword_needs_a_declared_code": "R-42",
    "test_R37_R45_pass6.py::test_R43_ideal_area_includes_non_embedded_reinforcement": "R-43",
    "test_R37_R45_pass6.py::test_R45_n_my_file_is_labelled_My": "R-45",
    "test_pass10.py::test_R52_pure_axial_overload_is_not_zero_utilisation": "R-52",
    "test_pass10.py::test_R53_documented_explicit_levels_load": "R-53",
    "test_pass11.py::test_R46_bar_declared_by_area_is_drawn_to_scale": "R-46",
    "test_pass12.py::test_R55_zero_demand_on_over_prestressed_section_is_not_verified": "R-55",
    "test_pass12.py::test_R54_thin_zone_keeps_its_area": "R-54",
    "test_pass12.py::test_R57_documented_bare_yaml_invocation_runs": "R-57",
    "test_pass7.py::test_R34_dump_shows_the_tendon_stress_after_an_interval": "R-34",
    "test_pass8.py::test_R46_polar_figure_draws_the_computed_curvatures": "R-46",
    "test_pass8.py::test_R46_missing_eta_is_not_a_zero_bar": "R-46",
    "test_pass9.py::test_R48_declared_phi_changes_the_loss": "R-48",
    "test_pass9.py::test_R48_unknown_declared_quantity_is_refused": "R-48",
    "test_pass9.py::test_R49_api_polar_plot_renders": "R-49",
}
