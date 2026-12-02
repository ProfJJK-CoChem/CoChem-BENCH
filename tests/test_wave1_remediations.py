#!/usr/bin/env python3
"""Zero-mock Wave 1 scientific remediation tests for CoChem-BENCH.

Covers:
1. Canonical-only enforcement and DLPNOExclusionFirewall (blocking DLPNO ranking/PES/CBS,
   allowing fixed-geometry DLPNO-LED only when explicitly flagged is_led_analysis=True).
2. Two-point (2,3) DZ/TZ CBS extrapolation structured warning (NON_BENCHMARK_DZ_TZ_WARNING,
   benchmark_qualified=False) and fail-closed strict_benchmark=True gate.
3. Core-valence basis consistency guard blocking all-electron (frozen_core=False / NoFrozenCore)
   correlation on valence-only bases (cc-pVXZ, aug-cc-pVXZ, def2-*).
4. T1/D1 single-reference caveat in verifier and provenance metadata.
"""

from __future__ import annotations

import inspect
import json
from pathlib import Path

import pytest

from cochem_bench.basis_manager import (
    is_core_valence_basis,
    validate_core_valence_basis_consistency,
)
from cochem_bench.extrapolate import (
    CBS_QUALITY_BENCHMARK_QUALIFIED,
    CBS_QUALITY_NON_BENCHMARK_DZ_TZ_WARNING,
    cbs_extrapolate,
    extrapolate_corr_power,
    extrapolate_scf_exponential,
)
from cochem_bench.orca_runner import run_orca_calculation, run_orca_input
from cochem_bench.orca_writer import (
    DLPNOExclusionFirewall,
    generate_canonical_ccsd_t,
    generate_counterpoise_input,
    generate_dlpno_ccsd_f12,
    generate_dlpno_ccsd_f12_with_metadata,
    validate_deck_core_valence_consistency,
)
from cochem_bench.provider import dispatch_operation
from cochem_bench.verifier import (
    T1_D1_SINGLE_REFERENCE_CAVEAT,
    audit_diagnostics,
    export_provenance_json,
    verify_multireference_gate,
)

H2_COORDS = [("H", 0.0, 0.0, 0.0), ("H", 0.0, 0.0, 0.74)]
H2O_COORDS = [
    ("O", 0.0, 0.0, 0.0),
    ("H", 0.0, 0.757, 0.586),
    ("H", 0.0, -0.757, 0.586),
]


# ==============================================================================
# 1. Canonical-Only Enforcement & DLPNOExclusionFirewall
# ==============================================================================
def test_default_methods_are_canonical_never_dlpno() -> None:
    """All default method signatures must use canonical CCSD(T) / CCSD(T)-F12/RI, never DLPNO."""
    for fn in (
        run_orca_calculation,
        generate_dlpno_ccsd_f12_with_metadata,
        generate_dlpno_ccsd_f12,
        generate_counterpoise_input,
    ):
        sig = inspect.signature(fn)
        default_method = sig.parameters["method"].default
        assert "DLPNO" not in str(default_method).upper()
        assert str(default_method) in {"CCSD(T)", "CCSD(T)-F12/RI"}

    deck, meta = generate_dlpno_ccsd_f12_with_metadata(H2_COORDS, basis="cc-pVDZ-F12")
    assert "CCSD(T)-F12/RI" in deck
    assert "DLPNO" not in deck
    assert meta["method"] == "CCSD(T)-F12/RI"


@pytest.mark.parametrize(
    "forbidden_method",
    [
        "DLPNO-CCSD(T)",
        "DLPNO-CCSD(T)-F12",
        "DLPNO-CCSD(T1)",
        "DLPNO-CCSD(T1)-F12",
        "DLPNO-MP2",
        "DLPNO-LED",
    ],
)
def test_dlpno_firewall_blocks_ranking_pes_cbs_without_led_flag(
    forbidden_method: str,
    tmp_path: Path,
) -> None:
    """Any DLPNO method without explicit is_led_analysis=True must fail closed with ValueError."""
    with pytest.raises(ValueError, match="DLPNOExclusionFirewall"):
        DLPNOExclusionFirewall.validate(forbidden_method)

    with pytest.raises(ValueError, match="DLPNOExclusionFirewall"):
        generate_dlpno_ccsd_f12(H2_COORDS, basis="cc-pVTZ", method=forbidden_method)

    with pytest.raises(ValueError, match="DLPNOExclusionFirewall"):
        generate_counterpoise_input(
            [("O", 0.0, 0.0, 0.0)],
            [("H", 0.0, 0.0, 0.96)],
            basis="aug-cc-pVTZ",
            method=forbidden_method,
        )

    with pytest.raises(ValueError, match="DLPNOExclusionFirewall"):
        run_orca_calculation(
            H2_COORDS,
            tmp_path / "blocked_dlpno",
            basis="cc-pVTZ",
            method=forbidden_method,
        )

    raw_deck = f"! {forbidden_method} cc-pVTZ AutoAux\n* xyz 0 1\nH 0 0 0\nH 0 0 0.74\n*\n"
    with pytest.raises(ValueError, match="DLPNOExclusionFirewall"):
        run_orca_input(raw_deck, tmp_path / "blocked_raw")


def test_dlpno_firewall_allows_fixed_geometry_led_only_when_explicitly_flagged() -> None:
    """Fixed-geometry DLPNO-LED is allowed iff is_led_analysis=True, is_opt=False, is_cbs=False."""
    deck, meta = generate_dlpno_ccsd_f12_with_metadata(
        H2O_COORDS,
        basis="cc-pVTZ",
        method="DLPNO-CCSD(T) LED",
        pno_setting="TightPNO",
        is_opt=False,
        is_led_analysis=True,
    )
    assert "DLPNO-CCSD(T) LED" in deck
    assert "TightPNO" in deck
    assert meta["is_led_analysis"] is True

    # Deck-level validation also accepts explicit fixed-geometry DLPNO-LED
    DLPNOExclusionFirewall.validate_deck(deck, is_led_analysis=True)

    # Optimization with DLPNO-LED must fail closed
    with pytest.raises(ValueError, match="fixed-geometry"):
        generate_dlpno_ccsd_f12(
            H2O_COORDS,
            basis="cc-pVTZ",
            method="DLPNO-CCSD(T) LED",
            is_opt=True,
            is_led_analysis=True,
        )

    # CBS with DLPNO-LED must fail closed
    with pytest.raises(ValueError, match="CBS"):
        generate_dlpno_ccsd_f12(
            H2O_COORDS,
            basis="cc-pVTZ/QZ",
            method="DLPNO-CCSD(T) LED",
            is_opt=False,
            is_led_analysis=True,
        )

    # Non-LED DLPNO method must fail closed even if is_led_analysis=True
    with pytest.raises(ValueError, match="DLPNO-LED"):
        generate_dlpno_ccsd_f12(
            H2O_COORDS,
            basis="cc-pVTZ",
            method="DLPNO-CCSD(T)-F12",
            is_opt=False,
            is_led_analysis=True,
        )


# ==============================================================================
# 2. Two-Point (2,3) DZ/TZ CBS Extrapolation Warning & Strict Gate
# ==============================================================================
@pytest.mark.parametrize("family", ["cc-pVnZ", "aug-cc-pVnZ", "def2"])
def test_cbs_dz_tz_two_point_flags_non_benchmark_warning_and_fails_strict(family: str) -> None:
    """(2,3) DZ/TZ extrapolation emits NON_BENCHMARK_DZ_TZ_WARNING and fails closed under strict_benchmark=True."""
    with pytest.warns(UserWarning, match="NON_BENCHMARK_DZ_TZ_WARNING"):
        res = cbs_extrapolate(
            e_scf_x=-76.026,
            e_scf_y=-76.057,
            e_corr_x=-0.214,
            e_corr_y=-0.275,
            x=2,
            y=3,
            basis_family=family,
            scheme="helgaker",
        )

    assert res.cbs_quality_tier == CBS_QUALITY_NON_BENCHMARK_DZ_TZ_WARNING
    assert res.benchmark_qualified is False
    assert len(res.warnings) == 1
    assert "(3,4)" in res.warnings[0]
    assert "(4,5)" in res.warnings[0]
    assert any("(3,4)" in rec for rec in res.recommended_pairs)
    assert any("(4,5)" in rec for rec in res.recommended_pairs)

    with pytest.raises(ValueError, match="NON_BENCHMARK_DZ_TZ_WARNING"):
        cbs_extrapolate(
            e_scf_x=-76.026,
            e_scf_y=-76.057,
            e_corr_x=-0.214,
            e_corr_y=-0.275,
            x=2,
            y=3,
            basis_family=family,
            scheme="helgaker",
            strict_benchmark=True,
        )


@pytest.mark.parametrize(("family", "pair"), [("cc-pVnZ", (3, 4)), ("cc-pVnZ", (4, 5)), ("def2", (3, 4))])
def test_cbs_tz_qz_and_qz_5z_are_benchmark_qualified(family: str, pair: tuple[int, int]) -> None:
    """(3,4) and (4,5) extrapolations pass strict_benchmark=True as BENCHMARK_QUALIFIED."""
    res = cbs_extrapolate(
        e_scf_x=-76.057,
        e_scf_y=-76.065,
        e_corr_x=-0.275,
        e_corr_y=-0.290,
        x=pair[0],
        y=pair[1],
        basis_family=family,
        scheme="helgaker",
        strict_benchmark=True,
    )
    assert res.cbs_quality_tier == CBS_QUALITY_BENCHMARK_QUALIFIED
    assert res.benchmark_qualified is True
    assert res.warnings == []


def test_provider_cbs_dispatch_exposes_dz_tz_warning_and_strict_gate() -> None:
    """bench_provider dispatch_operation enforces strict_benchmark and returns structured tier metadata."""
    with pytest.warns(UserWarning, match="NON_BENCHMARK_DZ_TZ_WARNING"):
        out = dispatch_operation(
            "cbs_extrapolate",
            {
                "e_scf_x": -76.026,
                "e_scf_y": -76.057,
                "e_corr_x": -0.214,
                "e_corr_y": -0.275,
                "x": 2,
                "y": 3,
                "basis_family": "def2",
            },
        )
    assert out["cbs_quality_tier"] == "NON_BENCHMARK_DZ_TZ_WARNING"
    assert out["benchmark_qualified"] is False

    with pytest.raises(ValueError, match="NON_BENCHMARK_DZ_TZ_WARNING"):
        dispatch_operation(
            "cbs_extrapolate",
            {
                "e_scf_x": -76.026,
                "e_scf_y": -76.057,
                "e_corr_x": -0.214,
                "e_corr_y": -0.275,
                "x": 2,
                "y": 3,
                "basis_family": "def2",
                "strict_benchmark": True,
            },
        )


# ==============================================================================
# 3. Core-Valence Basis Consistency Guard
# ==============================================================================
@pytest.mark.parametrize(
    "valence_basis",
    ["cc-pVDZ", "cc-pVTZ", "cc-pVQZ", "aug-cc-pVTZ", "cc-pVTZ-F12", "def2-SVP", "def2-TZVP", "def2-QZVPP"],
)
def test_all_electron_correlation_blocked_on_valence_only_bases(
    valence_basis: str,
    tmp_path: Path,
) -> None:
    """frozen_core=False / NoFrozenCore must fail closed on valence-only bases."""
    assert is_core_valence_basis(valence_basis) is False

    with pytest.raises(ValueError, match="Core-valence basis consistency"):
        validate_core_valence_basis_consistency(valence_basis, frozen_core=False)

    with pytest.raises(ValueError, match="Core-valence basis consistency"):
        validate_core_valence_basis_consistency(valence_basis, frozen_core=True, keywords="CCSD(T) NoFrozenCore")

    with pytest.raises(ValueError, match="Core-valence basis consistency"):
        generate_canonical_ccsd_t(H2O_COORDS, basis=valence_basis, frozen_core=False)

    raw_deck = f"! CCSD(T) {valence_basis} NoFrozenCore\n* xyz 0 1\nH 0 0 0\nH 0 0 0.74\n*\n"
    with pytest.raises(ValueError, match="Core-valence basis consistency"):
        run_orca_input(raw_deck, tmp_path / "bad_ae_deck")


@pytest.mark.parametrize(
    "cv_basis",
    ["cc-pCVTZ", "aug-cc-pCVTZ", "cc-pwCVTZ", "aug-cc-pwCVQZ", "cc-pwCVTZ-DK"],
)
def test_all_electron_correlation_permitted_on_core_valence_bases(cv_basis: str) -> None:
    """frozen_core=False is allowed on core-valence families and emits NoFrozenCore."""
    assert is_core_valence_basis(cv_basis) is True
    validate_core_valence_basis_consistency(cv_basis, frozen_core=False)

    deck, meta = generate_dlpno_ccsd_f12_with_metadata(
        H2O_COORDS,
        basis=cv_basis,
        method="CCSD(T)",
        rel_mode="none",
        frozen_core=False,
    )
    assert "NoFrozenCore" in deck
    assert meta["frozen_core"] is False
    assert meta["core_valence_basis"] is True


def test_all_electron_blocks_zora_downgrade_to_valence_def2() -> None:
    """If ZORA maps a cc-pwCVTZ request to valence-only ZORA-def2-TZVP, frozen_core=False must fail closed."""
    hbr = [("Br", 0.0, 0.0, 0.0), ("H", 0.0, 0.0, 1.414)]
    with pytest.warns(UserWarning, match="ZORA-def2-TZVP"):
        with pytest.raises(ValueError, match="Core-valence basis consistency"):
            generate_dlpno_ccsd_f12_with_metadata(
                hbr,
                basis="cc-pwCVTZ",
                method="CCSD(T)",
                rel_mode="ZORA",
                frozen_core=False,
            )


# ==============================================================================
# 4. T1/D1 Single-Reference Caveat
# ==============================================================================
def test_t1_d1_single_reference_caveat_present_in_all_verifier_metadata(tmp_path: Path) -> None:
    """Passing T1/D1 must explicitly document that it is a necessary screen, not standalone proof."""
    sample_orca = """
    Program Version 6.1.1  -  RELEASE   -
    SCF CONVERGED AFTER 10 CYCLES
    T1 diagnostic ... 0.008500
    D1 diagnostic ... 0.021000
    FINAL SINGLE POINT ENERGY -76.332269571000
    ****ORCA TERMINATED NORMALLY****
    """
    gate = verify_multireference_gate(sample_orca, spin_multiplicity=1)
    assert gate["passed"] is True
    assert gate["single_reference_caveat"] == T1_D1_SINGLE_REFERENCE_CAVEAT
    assert "necessary screen" in gate["single_reference_caveat"].lower()
    assert "not a standalone proof" in gate["single_reference_caveat"].lower()
    assert gate["t1_d1_is_sufficient_proof"] is False

    audit = audit_diagnostics(sample_orca, spin_multiplicity=1)
    assert audit["passed"] is True
    assert audit["single_reference_caveat"] == T1_D1_SINGLE_REFERENCE_CAVEAT
    assert audit["t1_d1_is_sufficient_proof"] is False

    prov_path = tmp_path / "prov.json"
    prov = export_provenance_json(
        {"method": "CCSD(T)", "basis": "cc-pVTZ"},
        {"final_single_point_energy_eh": -76.332269571},
        output_path=prov_path,
    )
    assert prov["single_reference_caveat"] == T1_D1_SINGLE_REFERENCE_CAVEAT
    assert prov["t1_d1_is_sufficient_proof"] is False
    loaded = json.loads(prov_path.read_text(encoding="utf-8"))
    assert loaded["single_reference_caveat"] == T1_D1_SINGLE_REFERENCE_CAVEAT
    assert loaded["t1_d1_is_sufficient_proof"] is False


# ==============================================================================
# 5. V-A6 Audit Hardening Regression Tests
# ==============================================================================
def test_va6_commented_doled_refused_and_optts_copt_numgrad_blocked_on_dlpno_led() -> None:
    """V-A6 fix 1: commented '# DoLED true' cannot bypass DLPNO firewall; OptTS/COPT/NumGrad blocked."""
    commented_doled_deck = (
        "! DLPNO-CCSD(T) cc-pVTZ AutoAux\n"
        "%mdci\n"
        "  # DoLED true\n"
        "end\n"
        "* xyz 0 1\nH 0 0 0\nH 0 0 0.74\n*\n"
    )
    with pytest.raises(ValueError, match="DLPNOExclusionFirewall"):
        DLPNOExclusionFirewall.validate_deck(commented_doled_deck, is_led_analysis=True)

    # Active (uncommented) DoLED true on fixed-geometry SP is accepted
    active_doled_deck = (
        "! DLPNO-CCSD(T) cc-pVTZ AutoAux\n"
        "%mdci\n"
        "  DoLED true\n"
        "end\n"
        "* xyz 0 1\nH 0 0 0\nH 0 0 0.74\n*\n"
    )
    DLPNOExclusionFirewall.validate_deck(active_doled_deck, is_led_analysis=True)

    for forbidden_opt_kw in (
        "Opt",
        "OptTS",
        "COPT",
        "GDIIS-COPT",
        "TightOpt",
        "VeryTightOpt",
        "LooseOpt",
        "NumGrad",
    ):
        opt_led_deck = (
            f"! DLPNO-CCSD(T) LED {forbidden_opt_kw} cc-pVTZ AutoAux\n"
            "* xyz 0 1\nH 0 0 0\nH 0 0 0.74\n*\n"
        )
        with pytest.raises(ValueError, match="DLPNOExclusionFirewall"):
            DLPNOExclusionFirewall.validate_deck(opt_led_deck, is_led_analysis=True)

        with pytest.raises(ValueError, match="DLPNOExclusionFirewall"):
            DLPNOExclusionFirewall.validate(
                f"DLPNO-CCSD(T) LED {forbidden_opt_kw}",
                is_led_analysis=True,
                is_opt=False,
            )


def test_va6_basis_block_valence_override_blocked_under_nofrozencore(tmp_path: Path) -> None:
    """V-A6 fix 2: %basis Basis / NewGTO valence overrides must fail closed even if ! line has cc-pCVTZ."""
    basis_override_deck = (
        "! CCSD(T) cc-pCVTZ NoFrozenCore\n"
        "%basis\n"
        '  Basis "cc-pVTZ"\n'
        "end\n"
        "* xyz 0 1\nO 0 0 0\nH 0 0 0.96\n*\n"
    )
    with pytest.raises(ValueError, match="Core-valence basis consistency"):
        validate_deck_core_valence_consistency(basis_override_deck)
    with pytest.raises(ValueError, match="Core-valence basis consistency"):
        run_orca_input(basis_override_deck, tmp_path / "blocked_basis_override")

    newgto_heavy_valence_deck = (
        "! CCSD(T) cc-pCVTZ NoFrozenCore\n"
        "%basis\n"
        '  NewGTO O "def2-TZVP" end\n'
        "end\n"
        "* xyz 0 1\nO 0 0 0\nH 0 0 0.96\n*\n"
    )
    with pytest.raises(ValueError, match="Core-valence basis consistency"):
        validate_deck_core_valence_consistency(newgto_heavy_valence_deck)

    # Valid core-valence %basis override and H-only valence NewGTO must pass
    valid_cv_override_deck = (
        "! CCSD(T) NoFrozenCore\n"
        "%basis\n"
        '  Basis "cc-pwCVTZ"\n'
        '  NewGTO H "cc-pVTZ" end\n'
        "end\n"
        "* xyz 0 1\nO 0 0 0\nH 0 0 0.96\n*\n"
    )
    validate_deck_core_valence_consistency(valid_cv_override_deck)


def test_va6_standalone_cbs_helpers_warn_and_fail_strict_on_dz_tz() -> None:
    """V-A6 fix 3: standalone (2,3) SCF and correlation CBS helpers emit warning and support strict_benchmark."""
    with pytest.warns(UserWarning, match="NON_BENCHMARK_DZ_TZ_WARNING"):
        scf_cbs = extrapolate_scf_exponential(-76.026, -76.057, x=2, y=3, alpha=4.42)
    assert scf_cbs < -76.057

    with pytest.warns(UserWarning, match="NON_BENCHMARK_DZ_TZ_WARNING"):
        corr_cbs = extrapolate_corr_power(-0.214, -0.275, x=2, y=3, beta=3.0)
    assert corr_cbs < -0.275

    with pytest.raises(ValueError, match="NON_BENCHMARK_DZ_TZ_WARNING"):
        extrapolate_scf_exponential(-76.026, -76.057, x=2, y=3, alpha=4.42, strict_benchmark=True)

    with pytest.raises(ValueError, match="NON_BENCHMARK_DZ_TZ_WARNING"):
        extrapolate_corr_power(-0.214, -0.275, x=2, y=3, beta=3.0, strict_benchmark=True)

    # (3,4) passes strict_benchmark=True cleanly
    assert extrapolate_scf_exponential(-76.057, -76.065, x=3, y=4, alpha=5.46, strict_benchmark=True) < -76.065
    assert extrapolate_corr_power(-0.275, -0.290, x=3, y=4, beta=3.0, strict_benchmark=True) < -0.290

