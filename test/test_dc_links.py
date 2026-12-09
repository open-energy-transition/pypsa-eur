# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT

"""Tests for DC links and the transmission limit under overnight, myopic and perfect foresight."""

import numpy as np
import pandas as pd
import pypsa
import pytest

from scripts.add_brownfield import (
    add_brownfield,
    disable_grid_expansion_if_limit_hit,
    fix_built_transmission,
)
from scripts.make_summary import calculate_metrics
from scripts.prepare_network import (
    fix_dc_links,
    remove_branches_not_standing,
    set_transmission_limit,
)

COSTS = pd.DataFrame(
    {"capital_cost": [0.02, 0.01, 0.0, 0.0]},
    index=["HVAC overhead", "HVDC overhead", "HVDC submarine", "HVDC inverter pair"],
)
CONFIRMED = ["under_construction", "confirmed", "in_permitting"]
PROJECTS = pd.DataFrame(
    {
        "project_status": [
            "confirmed",
            "under_consideration",
            "planned_not_yet_permitting",
        ],
        "build_year": [2040, 2025, 2040],
        "p_nom_project": [30.0, 40.0, 20.0],
    },
    index=["dc-confirmed", "dc-candidate", "dc-late"],
)
LOADS = {2030: 160.0, 2040: 220.0}
LINE = dict(bus0="b0", bus1="b1", length=100.0, x=0.1, carrier="AC")
FIXED = dict(p_nom_min=0.0, p_nom_max=np.inf, p_nom_extendable=False)


def network(
    load: float = 160.0,
    projects: pd.DataFrame = PROJECTS,
    year: int = 2030,
    project_p_nom: float | pd.Series = 0.0,
    late_line: bool = False,
) -> pypsa.Network:
    n = pypsa.Network()
    n.set_snapshots(pd.date_range(f"{year}-01-01", periods=2, freq="h"))
    n.add("Carrier", ["AC", "DC"])
    n.add("Bus", ["b0", "b1"], carrier="AC")
    n.add("Generator", "cheap", bus="b0", p_nom=1000, marginal_cost=1)
    n.add("Generator", "dear", bus="b1", p_nom=1000, marginal_cost=100)
    n.add("Load", "load", bus="b1", p_set=load)
    branch = dict(bus0="b0", bus1="b1", length=100.0, carrier="DC", p_min_pu=-1)
    n.add("Line", "line", s_nom=100, **LINE)
    if late_line:
        n.add("Line", "line-late", s_nom=20, build_year=2035, **LINE)
    n.add("Link", "dc", p_nom=50, **branch)
    n.add("Link", projects.index, p_nom=project_p_nom, **branch, **projects)
    n.links["underwater_fraction"] = 0.0
    return n


def prepared(
    limit: str, horizon: int, load: float = 160.0, late_line: bool = False
) -> pypsa.Network:
    n = network(load, late_line=late_line)
    remove_branches_not_standing(n, horizon)
    set_transmission_limit(n, "v", limit, COSTS)
    fix_dc_links(n, CONFIRMED)
    return n


def brownfield(n: pypsa.Network, n_p: pypsa.Network) -> pypsa.Network:
    fix_built_transmission(n, n_p, 2030)
    add_brownfield(n, n_p, 2040, capacity_threshold=0.1)
    disable_grid_expansion_if_limit_hit(n)
    return n


def solved(n: pypsa.Network) -> pypsa.Network:
    n.optimize(solver_name="highs")
    return n


def myopic(
    limits: dict[int, str], loads: dict[int, float] = LOADS, late_line: bool = False
) -> pypsa.Network:
    previous = solved(prepared(limits[2030], 2030, loads[2030], late_line))
    n = prepared(limits[2040], 2040, loads[2040], late_line)
    return brownfield(n, previous)


def candidate(p_nom_max: float) -> dict:
    return dict(p_nom=0.0, p_nom_min=0.0, p_nom_max=p_nom_max, p_nom_extendable=True)


@pytest.mark.parametrize(
    ("horizon", "lines", "links"),
    [
        (2030, ["line", "replaced"], ["dc", "dc-candidate"]),
        (2035, ["line", "line-late"], ["dc", "dc-candidate"]),
        (
            2040,
            ["line", "line-late"],
            ["dc", "dc-confirmed", "dc-candidate", "dc-late"],
        ),
    ],
)
def test_remove_branches_not_standing(horizon, lines, links):
    n = network(late_line=True)
    n.add("Line", "replaced", s_nom=100, build_year=1990, lifetime=45, **LINE)
    n.add("Link", "ac-late", bus0="b0", bus1="b1", carrier="AC", build_year=2050)
    remove_branches_not_standing(n, horizon)
    assert n.lines.index.tolist() == lines
    assert n.links.index.tolist() == links + ["ac-late"]


@pytest.mark.parametrize(
    ("horizon", "projects"),
    [
        (2030, {}),
        (
            2040,
            {"dc-confirmed": dict(FIXED, p_nom=30.0), "dc-late": candidate(20.0)},
        ),
    ],
    ids=["before-build-year", "at-build-year"],
)
def test_fix_dc_links(horizon, projects):
    n = prepared("1.25", horizon)
    attrs = ["p_nom", "p_nom_min", "p_nom_max", "p_nom_extendable"]
    assert n.links[attrs].to_dict("index") == {
        "dc": dict(FIXED, p_nom=50.0),
        "dc-candidate": candidate(40.0),
        **projects,
    }
    assert n.lines.s_nom_extendable.all()


@pytest.mark.parametrize(("p_nom_max", "expected"), [(np.inf, 40.0), (25.0, 25.0)])
def test_dc_link_candidate_keeps_lower_p_nom_max(p_nom_max, expected):
    n = network()
    n.links.loc["dc-candidate", "p_nom_max"] = p_nom_max
    fix_dc_links(n, CONFIRMED)
    assert n.links.at["dc-candidate", "p_nom_max"] == expected


@pytest.mark.parametrize("period", [None, 2030])
@pytest.mark.parametrize(
    ("factor", "constant", "lines_extendable"),
    [("1.25", 12500.0, True), ("1.0", 10000.0, False), ("0.9", 9000.0, False)],
)
def test_transmission_limit_covers_ac_lines(factor, constant, lines_extendable, period):
    n = network()
    set_transmission_limit(n, "v", factor, COSTS, investment_period=period)
    gc = n.global_constraints
    assert gc.constant.tolist() == pytest.approx([constant])
    assert gc.carrier_attribute.tolist() == ["AC"]
    assert n.lines.s_nom_extendable.all() == lines_extendable
    assert not n.links.p_nom_extendable.any()


def test_myopic_fixes_candidate_built_in_earlier_horizon():
    n = myopic({2030: "1.25", 2040: "1.25"})
    attrs = ["p_nom", "p_nom_extendable"]
    assert n.links.loc[n.links.carrier == "DC", attrs].to_dict("index") == {
        "dc": dict(p_nom=50.0, p_nom_extendable=False),
        "dc-confirmed": dict(p_nom=30.0, p_nom_extendable=False),
        "dc-candidate": dict(p_nom=pytest.approx(10.0), p_nom_extendable=False),
        "dc-late": dict(p_nom=0.0, p_nom_extendable=True),
    }
    assert n.global_constraints.constant.tolist() == pytest.approx([12500.0])
    n = solved(n)
    assert n.links.p_nom_opt.to_dict() == pytest.approx(
        {"dc": 50.0, "dc-confirmed": 30.0, "dc-candidate": 10.0, "dc-late": 20.0}
    )
    assert n.lines.s_nom_opt["line"] == pytest.approx(110.0)


def test_myopic_adds_line_project_from_its_horizon():
    n = myopic({2030: "1.25", 2040: "1.25"}, late_line=True)
    assert n.lines.s_nom_min.to_dict() == pytest.approx(
        {"line": 100.0, "line-late": 20.0}
    )
    assert n.global_constraints.constant.tolist() == pytest.approx([15000.0])


@pytest.mark.parametrize(
    ("build", "constant"),
    [
        (lambda: prepared("1.05", 2040, 260.0), 10500.0),
        (lambda: myopic({2030: "1.25", 2040: "1.05"}), 10500.0),
        (
            lambda: myopic({2030: "1.1", 2040: "1.2"}, {2030: 260.0, 2040: 300.0}),
            12000.0,
        ),
    ],
    ids=["overnight", "myopic", "myopic-expanded-before"],
)
def test_transmission_limit_binds_on_ac_lines(build, constant):
    n = solved(build())
    metrics = calculate_metrics(n)
    assert n.global_constraints.constant.tolist() == pytest.approx([constant])
    assert n.global_constraints.mu.abs().sum() > 0
    assert metrics["line_volume_AC"] == pytest.approx(metrics["line_volume_limit"])
    assert metrics["line_volume_DC"] > 0
