# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT

"""Tests for perfect foresight utility functions in scripts/prepare_perfect_foresight.py."""

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pypsa
import pytest

from scripts.make_summary import calculate_metrics
from scripts.prepare_network import (
    fix_dc_links,
    remove_branches_not_standing,
    set_transmission_limit,
)
from scripts.prepare_perfect_foresight import (
    adjust_stores_for_perfect_foresight,
    apply_investment_period_weightings,
    get_investment_weighting,
)
from scripts.prepare_perfect_foresight import main as prepare_perfect_foresight
from test.test_dc_links import COSTS, network

HORIZONS = [2030, 2040]
LIMITS = {2030: "1.05", 2040: "1.2"}
LOADS = {2030: 200.0, 2040: 260.0}
VOLUMES = {2030: 10000.0, 2040: 12000.0}
CONFIRMED = ["under_construction", "confirmed"]
PROJECTS = pd.DataFrame(
    {
        "project_status": ["confirmed", "in_permitting"],
        "build_year": [2040, 2035],
        "p_nom_project": [30.0, 40.0],
    },
    index=["dc-confirmed", "dc-candidate"],
)


class TestGetInvestmentWeighting:
    """Tests for get_investment_weighting function."""

    def test_equal_periods_basic(self):
        """Test with three equal 10-year periods."""
        time_weighting = pd.Series([10, 10, 10], index=[2030, 2040, 2050])
        result = get_investment_weighting(time_weighting, r=0.01)

        # Check that we get three weightings
        assert len(result) == 3
        # Check that earlier periods have higher weights (due to discounting)
        assert result[2030] > result[2040] > result[2050]
        # All values should be positive
        assert (result > 0).all()

    def test_equal_periods_zero_discount(self):
        """Test with zero discount rate - all periods should have equal weight."""
        time_weighting = pd.Series([10, 10, 10], index=[2030, 2040, 2050])
        result = get_investment_weighting(time_weighting, r=0.0)

        # With zero discount, all periods have equal weight (equal to duration)
        np.testing.assert_allclose(result.values, [10.0, 10.0, 10.0], rtol=1e-10)

    def test_unequal_periods(self):
        """Test with unequal period lengths."""
        time_weighting = pd.Series([10, 15, 5], index=[2030, 2045, 2060])
        result = get_investment_weighting(time_weighting, r=0.02)

        # Check dimensions
        assert len(result) == 3
        # Second period has longer duration (15 years) so higher weight despite being later
        # Third period is both shorter and later, so lowest weight
        assert result[2045] > result[2030] > result[2060]

    def test_high_discount_rate(self):
        """Test with high discount rate (5%)."""
        time_weighting = pd.Series([10, 10, 10], index=[2030, 2040, 2050])
        result_high = get_investment_weighting(time_weighting, r=0.05)
        result_low = get_investment_weighting(time_weighting, r=0.01)

        # Higher discount rate should make earlier periods more valuable
        # (ratio of 2030/2050 should be larger with higher discount)
        ratio_high = result_high[2030] / result_high[2050]
        ratio_low = result_low[2030] / result_low[2050]
        assert ratio_high > ratio_low

    def test_single_period(self):
        """Test with single period."""
        time_weighting = pd.Series([10], index=[2030])
        result = get_investment_weighting(time_weighting, r=0.02)

        assert len(result) == 1
        # Single period weight is discounted sum from year 0 to 10
        expected = sum(1 / (1.02) ** t for t in range(0, 10))
        np.testing.assert_allclose(result[2030], expected, rtol=1e-10)

    def test_two_periods(self):
        """Test with two periods."""
        time_weighting = pd.Series([10, 10], index=[2030, 2040])
        result = get_investment_weighting(time_weighting, r=0.02)

        assert len(result) == 2
        assert result[2030] > result[2040]

    def test_five_year_periods(self):
        """Test with shorter 5-year periods."""
        time_weighting = pd.Series([5, 5, 5, 5], index=[2030, 2035, 2040, 2045])
        result = get_investment_weighting(time_weighting, r=0.03)

        assert len(result) == 4
        # Should be monotonically decreasing
        assert all(result.iloc[i] > result.iloc[i + 1] for i in range(3))

    def test_typical_pypsa_eur_scenario(self):
        """Test with typical PyPSA-Eur planning horizons."""
        # Common scenario: 2030, 2040, 2050 with 10-year gaps
        time_weighting = pd.Series([10, 10, 10], index=[2030, 2040, 2050])
        result = get_investment_weighting(time_weighting, r=0.01)

        # Verify result structure
        assert result.index.tolist() == [2030, 2040, 2050]
        # First period should have highest weight
        assert result[2030] == result.max()
        # Last period should have lowest weight
        assert result[2050] == result.min()

    def test_weightings_sum_property(self):
        """Test that weightings have reasonable sum (< total time horizon)."""
        time_weighting = pd.Series([10, 10, 10], index=[2030, 2040, 2050])
        result = get_investment_weighting(time_weighting, r=0.02)

        # Sum of weighted years should be less than total years due to discounting
        total_years = time_weighting.sum()
        weighted_sum = result.sum()
        assert weighted_sum < total_years


class TestApplyInvestmentPeriodWeightings:
    """Tests for apply_investment_period_weightings function."""

    def test_basic_application(self):
        """Test basic application to multi-period network."""
        n = pypsa.Network()
        # Create multi-period network
        snapshots = pd.MultiIndex.from_product(
            [[2030, 2040, 2050], pd.date_range("2030-01-01", periods=3, freq="h")],
            names=["period", "timestep"],
        )
        n.set_snapshots(snapshots)

        apply_investment_period_weightings(n, social_discountrate=0.02)

        # Check that weightings were added
        assert "years" in n.investment_period_weightings.columns
        assert "objective" in n.investment_period_weightings.columns

        # Check dimensions
        assert len(n.investment_period_weightings) == 3

        # Check years column (should be 10, 10, 10 with ffill for last)
        np.testing.assert_array_equal(
            n.investment_period_weightings["years"].values, [10.0, 10.0, 10.0]
        )

        # Check objective weightings decrease
        obj = n.investment_period_weightings["objective"]
        assert obj[2030] > obj[2040] > obj[2050]

    def test_raises_on_empty_investment_periods(self):
        """Test that function raises error for network without investment periods."""
        n = pypsa.Network()
        n.set_snapshots(pd.date_range("2030-01-01", periods=10, freq="h"))

        with pytest.raises(
            ValueError, match="Cannot apply investment period weightings"
        ):
            apply_investment_period_weightings(n, social_discountrate=0.02)

    def test_single_period_network(self):
        """Test with single investment period."""
        n = pypsa.Network()
        snapshots = pd.MultiIndex.from_product(
            [[2030], pd.date_range("2030-01-01", periods=5, freq="h")],
            names=["period", "timestep"],
        )
        n.set_snapshots(snapshots)

        apply_investment_period_weightings(n, social_discountrate=0.02)

        # Should have weightings even for single period
        assert len(n.investment_period_weightings) == 1
        # Years should be filled (using ffill, so will be NaN converted to some value)
        assert not n.investment_period_weightings["years"].isna().all()

    def test_unequal_period_spacing(self):
        """Test with unevenly spaced investment periods."""
        n = pypsa.Network()
        snapshots = pd.MultiIndex.from_product(
            [[2030, 2045, 2060], pd.date_range("2030-01-01", periods=3, freq="h")],
            names=["period", "timestep"],
        )
        n.set_snapshots(snapshots)

        apply_investment_period_weightings(n, social_discountrate=0.03)

        # Check years are calculated correctly
        years = n.investment_period_weightings["years"]
        assert years[2030] == 15.0  # 2045 - 2030
        assert years[2045] == 15.0  # 2060 - 2045
        assert years[2060] == 15.0  # ffill from previous

    def test_zero_discount_rate(self):
        """Test with zero discount rate."""
        n = pypsa.Network()
        snapshots = pd.MultiIndex.from_product(
            [[2030, 2040, 2050], pd.date_range("2030-01-01", periods=3, freq="h")],
            names=["period", "timestep"],
        )
        n.set_snapshots(snapshots)

        apply_investment_period_weightings(n, social_discountrate=0.0)

        # With zero discount, objective weights should equal years
        obj = n.investment_period_weightings["objective"]
        years = n.investment_period_weightings["years"]
        np.testing.assert_allclose(obj.values, years.values, rtol=1e-10)

    def test_idempotency(self):
        """Test that applying weightings multiple times is idempotent."""
        n = pypsa.Network()
        snapshots = pd.MultiIndex.from_product(
            [[2030, 2040], pd.date_range("2030-01-01", periods=3, freq="h")],
            names=["period", "timestep"],
        )
        n.set_snapshots(snapshots)

        apply_investment_period_weightings(n, social_discountrate=0.02)
        first_result = n.investment_period_weightings.copy()

        # Apply again
        apply_investment_period_weightings(n, social_discountrate=0.02)
        second_result = n.investment_period_weightings.copy()

        # Results should be identical
        pd.testing.assert_frame_equal(first_result, second_result)

    def test_different_discount_rates(self):
        """Test that different discount rates produce different weightings."""
        n1 = pypsa.Network()
        n2 = pypsa.Network()

        for n in [n1, n2]:
            snapshots = pd.MultiIndex.from_product(
                [[2030, 2040, 2050], pd.date_range("2030-01-01", periods=3, freq="h")],
                names=["period", "timestep"],
            )
            n.set_snapshots(snapshots)

        apply_investment_period_weightings(n1, social_discountrate=0.01)
        apply_investment_period_weightings(n2, social_discountrate=0.05)

        # Objective weightings should differ
        obj1 = n1.investment_period_weightings["objective"]
        obj2 = n2.investment_period_weightings["objective"]

        # They should not be equal
        assert not np.allclose(obj1.values, obj2.values)

        # Higher discount rate should favor earlier periods more
        ratio1 = obj1[2030] / obj1[2050]
        ratio2 = obj2[2030] / obj2[2050]
        assert ratio2 > ratio1

    def test_four_periods(self):
        """Test with four investment periods."""
        n = pypsa.Network()
        snapshots = pd.MultiIndex.from_product(
            [
                [2030, 2040, 2050, 2060],
                pd.date_range("2030-01-01", periods=3, freq="h"),
            ],
            names=["period", "timestep"],
        )
        n.set_snapshots(snapshots)

        apply_investment_period_weightings(n, social_discountrate=0.02)

        assert len(n.investment_period_weightings) == 4
        obj = n.investment_period_weightings["objective"]
        # Should be strictly decreasing
        assert all(obj.iloc[i] > obj.iloc[i + 1] for i in range(3))

    def test_recalculation_on_growing_network(self):
        """Test that weightings change correctly when network grows (typical incremental use)."""
        # Simulate incremental composition: first 2030, then add 2040
        n = pypsa.Network()

        # First: single period [2030]
        snapshots1 = pd.MultiIndex.from_product(
            [[2030], pd.date_range("2030-01-01", periods=3, freq="h")],
            names=["period", "timestep"],
        )
        n.set_snapshots(snapshots1)
        apply_investment_period_weightings(n, social_discountrate=0.02)
        weight_2030_alone = n.investment_period_weightings.loc[2030, "objective"]

        # Now add 2040 (simulate concatenation)
        snapshots2 = pd.MultiIndex.from_product(
            [[2030, 2040], pd.date_range("2030-01-01", periods=3, freq="h")],
            names=["period", "timestep"],
        )
        n.set_snapshots(snapshots2)
        apply_investment_period_weightings(n, social_discountrate=0.02)
        weight_2030_with_2040 = n.investment_period_weightings.loc[2030, "objective"]

        # Weight for 2030 should change when 2040 is added
        # (because T changes in the formula)
        assert weight_2030_alone != weight_2030_with_2040


def horizon_network(
    horizon: int,
    limit: str,
    project_p_nom: str = "zero",
    confirmed: list[str] = CONFIRMED,
) -> pypsa.Network:
    p_nom = PROJECTS.p_nom_project if project_p_nom == "keep" else 0.0
    n = network(LOADS[horizon], PROJECTS, horizon, p_nom, late_line=True)
    remove_branches_not_standing(n, horizon)
    set_transmission_limit(n, "v", limit, COSTS, investment_period=horizon)
    fix_dc_links(n, confirmed)
    return n


def stack(
    limits: dict[int, str],
    confirmed: list[str] = CONFIRMED,
    project_p_nom: str = "zero",
) -> pypsa.Network:
    params = SimpleNamespace(horizons=HORIZONS, costs={"social_discountrate": 0.0})
    n = None
    for horizon in HORIZONS:
        n = prepare_perfect_foresight(
            horizon_network(horizon, limits[horizon], project_p_nom, confirmed),
            n,
            params,
            horizon,
        )
    return n


def reloaded(n: pypsa.Network, tmp_path: Path) -> pypsa.Network:
    n.export_to_netcdf(tmp_path / "composed.nc")
    return pypsa.Network(tmp_path / "composed.nc")


def solved(n: pypsa.Network) -> pypsa.Network:
    n.optimize(solver_name="highs", multi_investment_periods=True)
    return n


def volume(n: pypsa.Network, period: int) -> float:
    lines = n.lines[n.c.lines.get_active_assets(period)]
    return lines.length @ lines.s_nom_opt


@pytest.fixture
def perfect_network() -> pypsa.Network:
    return stack(LIMITS)


@pytest.mark.parametrize("kind", ["v", "c"])
@pytest.mark.parametrize(
    ("period", "name"), [(None, "l{}_limit"), (2040, "l{}_limit-2040")]
)
def test_set_transmission_limit_names_one_constraint_per_period(kind, period, name):
    n = horizon_network(2040, "opt")
    set_transmission_limit(n, kind, "1.25", COSTS, investment_period=period)
    gc = n.global_constraints
    assert gc.index.tolist() == [name.format(kind)]
    assert gc.investment_period.fillna(0).tolist() == [period or 0]


def test_lines_have_one_active_entity_per_period(perfect_network):
    n = perfect_network
    assert n.lines[["build_year", "lifetime"]].to_dict("index") == {
        "line-2030": {"build_year": 2030, "lifetime": 10.0},
        "line-2040": {"build_year": 2040, "lifetime": 10.0},
        "line-late-2040": {"build_year": 2040, "lifetime": 10.0},
    }
    active = {
        period: n.lines.index[n.c.lines.get_active_assets(period)].tolist()
        for period in HORIZONS
    }
    assert active == {2030: ["line-2030"], 2040: ["line-2040", "line-late-2040"]}


def test_one_transmission_limit_per_period(perfect_network):
    gc = perfect_network.global_constraints
    assert gc.investment_period.to_dict() == {f"lv_limit-{p}": p for p in HORIZONS}
    assert gc.constant.tolist() == pytest.approx([10500.0, 14400.0])
    assert set(gc.carrier_attribute) == {"AC"}


@pytest.mark.parametrize("project_p_nom", ["zero", "keep"])
@pytest.mark.parametrize(
    ("confirmed", "candidate"),
    [
        (CONFIRMED, dict(p_nom=0.0, p_nom_max=40.0, p_nom_extendable=True)),
        (
            CONFIRMED + ["in_permitting"],
            dict(p_nom=40.0, p_nom_max=np.inf, p_nom_extendable=False),
        ),
    ],
)
def test_dc_links_are_single_entities(confirmed, candidate, project_p_nom):
    n = stack(LIMITS, confirmed, project_p_nom)
    attrs = ["p_nom", "p_nom_max", "p_nom_extendable", "build_year"]
    assert n.links[attrs].to_dict("index") == {
        "dc": dict(p_nom=50.0, p_nom_max=np.inf, p_nom_extendable=False, build_year=0),
        "dc-confirmed": dict(
            p_nom=30.0, p_nom_max=np.inf, p_nom_extendable=False, build_year=2040
        ),
        "dc-candidate": dict(candidate, build_year=2035),
    }
    assert all(df.empty for df in n.c.links.dynamic.values())
    active = {
        period: n.links.index[n.c.links.get_active_assets(period)].tolist()
        for period in HORIZONS
    }
    assert active == {2030: ["dc"], 2040: ["dc", "dc-candidate", "dc-confirmed"]}


def test_transmission_limit_binds_per_period(perfect_network, tmp_path):
    n = solved(reloaded(perfect_network, tmp_path))
    volumes = {period: volume(n, period) for period in HORIZONS}
    assert volumes == pytest.approx(
        {p: float(LIMITS[p]) * VOLUMES[p] for p in HORIZONS}
    )
    assert n.links.p_nom_opt.to_dict() == pytest.approx(
        {"dc": 50.0, "dc-confirmed": 30.0, "dc-candidate": 40.0}
    )
    metrics = calculate_metrics(n)
    assert metrics.loc["line_volume_AC"].to_dict() == pytest.approx(
        metrics.loc["line_volume_limit"].to_dict()
    )


@pytest.mark.parametrize("myopic", [False, True])
def test_period_network_keeps_the_transmission_limit(perfect_network, myopic, tmp_path):
    pytest.importorskip("datarecord")
    from scripts.solve_datarecord import period_network

    n = reloaded(perfect_network, tmp_path)
    previous = solved(period_network(n, 2030, None)) if myopic else None
    m = solved(period_network(n, 2040, previous))
    assert m.links.p_nom_opt[["dc-confirmed", "dc-candidate"]].tolist() == (
        pytest.approx([30.0, 40.0])
    )
    assert volume(m, 2040) == pytest.approx(float(LIMITS[2040]) * VOLUMES[2040])


def test_custom_columns_of_later_components_keep_their_dtype(tmp_path):
    params = SimpleNamespace(horizons=HORIZONS, costs={"social_discountrate": 0.0})
    n = None
    for horizon in HORIZONS:
        n_horizon = horizon_network(horizon, LIMITS[horizon])
        n_horizon.add("Link", "h2", bus0="b0", bus1="b1")
        n_horizon.links["under_construction"] = n_horizon.links.index.map(
            {"dc": False, "dc-confirmed": True, "dc-candidate": False}
        )
        n = reloaded(prepare_perfect_foresight(n_horizon, n, params, horizon), tmp_path)
    assert n.links.under_construction.dtype == float
    assert n.links.under_construction.dropna().to_dict() == {
        "dc": 0.0,
        "dc-confirmed": 1.0,
        "dc-candidate": 0.0,
    }


@pytest.mark.parametrize("cyclic", [True, False])
def test_storage_units_cycle_per_period(cyclic):
    n = pypsa.Network()
    n.add("Bus", "bus")
    n.add("StorageUnit", "battery", bus="bus", cyclic_state_of_charge=cyclic)
    adjust_stores_for_perfect_foresight(n)
    assert n.storage_units.cyclic_state_of_charge_per_period.tolist() == [cyclic]
