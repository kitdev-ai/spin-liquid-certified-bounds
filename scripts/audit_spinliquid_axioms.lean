import MaxwellLean.SpinLiquid

/-!
# Spin-Liquid v2 Executable Lean 4 Axiom Audit (`Wave 1 + Wave 2`)

Run via:
  ELAN_HOME=<elan-home> PATH=<elan-home>/bin:$PATH \
  lake env lean scripts/audit_spinliquid_axioms.lean

Prints `#print axioms` for EVERY top-level Spin-Liquid v2 theorem across all 9 modules:
  Wave 1: Triangular13Cert, TriangularJ1J2Cert, ObservableEnclosure, ObservableCert, FrustrationFreeGap
  Wave 2: Kagome21Cert, Square21Cert, Triangular21Cert, Kagome24Cert
-/

open MaxwellLean.SpinLiquid

-- 1. Triangular13Cert (Tier A Pure Lean 4 Kernel, tri_13_star at J2/J1 = 1/8)
#print axioms tri13_J2_125_zeroSum_exact
#print axioms tri13_J2_125_eLB_eq
#print axioms tri13_J2_125_sector_dim_complete
#print axioms tri13_J2_125_all_blocks_posSemidef
#print axioms tri13_J2_125_thermodynamic_lower_bound

-- 2. TriangularJ1J2Cert (Pillar B: all 6 tri_19_hex Tier A+ points)
#print axioms tri19_d6_dim_complete
#print axioms tri19_J2_0_000_zeroSum_exact
#print axioms tri19_J2_0_000_bitexact_thermodynamic_lower_bound
#print axioms tri19_J2_0_080_zeroSum_exact
#print axioms tri19_J2_0_080_bitexact_thermodynamic_lower_bound
#print axioms tri19_J2_0_100_zeroSum_exact
#print axioms tri19_J2_0_100_bitexact_thermodynamic_lower_bound
#print axioms tri19_J2_0_120_zeroSum_exact
#print axioms tri19_J2_0_120_bitexact_thermodynamic_lower_bound
#print axioms tri19_J2_0_125_zeroSum_exact
#print axioms tri19_J2_0_125_bitexact_thermodynamic_lower_bound
#print axioms tri19_J2_0_140_zeroSum_exact
#print axioms tri19_J2_0_140_bitexact_thermodynamic_lower_bound

-- 3. ObservableEnclosure (Pillar C Theorems C1-C3)
#print axioms observable_enclosure_of_tilted_bounds
#print axioms bond_correlation_enclosure_of_J2_sweep
#print axioms periodic_bravais_observable_enclosure

-- 4. ObservableCert (Pillar C Instantiated Enclosures)
#print axioms tri19_J2_125_C1_C2_enclosure_parametric
#print axioms tri19_J2_125_C1_C2_dmrg_eval
#print axioms kagome_R6_plus_zeroSum_exact
#print axioms kagome_R6_minus_zeroSum_exact
#print axioms kagome_R6_enclosure_dmrg_eval
#print axioms kagome_R6_enclosure_parametric
#print axioms kagome_C2_plus_zeroSum_exact
#print axioms kagome_C2_minus_zeroSum_exact
#print axioms kagome_C2_enclosure_dmrg_eval
#print axioms kagome_C2_enclosure_parametric
#print axioms kagome_dimer2_opp_plus_zeroSum_exact
#print axioms kagome_dimer2_opp_minus_zeroSum_exact
#print axioms kagome_dimer2_opp_enclosure_dmrg_eval
#print axioms kagome_dimer2_opp_enclosure_parametric
#print axioms kagome_chiral2_plus_zeroSum_exact
#print axioms kagome_chiral2_minus_zeroSum_exact
#print axioms kagome_chiral2_enclosure_dmrg_eval
#print axioms kagome_chiral2_enclosure_parametric

-- 5. FrustrationFreeGap (Standalone Frustration-Free Spectral Gap)
#print axioms spectral_gap_of_sq_ge_gamma_mul
#print axioms knabe_operator_gap_from_local_decomposition

-- 6. Kagome21Cert (Wave 2: kagome_21_trihex + kagome_12_star, -6769/15000)
#print axioms kagome21_12_zeroSum_exact
#print axioms kagome21_d3_dim_complete
#print axioms kagome12_d6_dim_complete
#print axioms kagome21_12_weight_and_record
#print axioms kagome21_12_bitexact_thermodynamic_lower_bound

-- 7. Square21Cert (Wave 2: square_21_octagon, -5087/10000)
#print axioms square21_v2_zeroSum_exact
#print axioms square21_v2_d4_dim_complete
#print axioms square21_v2_beats_square18_and_qmbcertify
#print axioms square21_v2_bitexact_thermodynamic_lower_bound

-- 8. Triangular21Cert (Wave 2: tri_21_tri at J2 = 0, 0.10, 0.125)
#print axioms tri21_d3_dim_complete
#print axioms tri21_J2_0_000_zeroSum_exact
#print axioms tri21_J2_0_000_weight_identity
#print axioms tri21_J2_0_000_bitexact_thermodynamic_lower_bound
#print axioms tri21_J2_0_100_zeroSum_exact
#print axioms tri21_J2_0_100_weight_identity
#print axioms tri21_J2_0_100_bitexact_thermodynamic_lower_bound
#print axioms tri21_J2_0_125_zeroSum_exact
#print axioms tri21_J2_0_125_weight_identity
#print axioms tri21_J2_0_125_bitexact_thermodynamic_lower_bound

-- 9. Kagome24Cert (Wave 2 FLAGSHIP: kagome_24_d6, -1799/4000, shatters -0.450 J)
#print axioms kagome24_v2_zeroSum_exact
#print axioms kagome24_v2_d6_z2_dim_complete
#print axioms kagome24_v2_shatters_minus_0450
#print axioms kagome24_v2_bitexact_thermodynamic_lower_bound
