# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT

import gc
import weakref
from pathlib import Path

import pandas as pd
import pypsa
import pytest

from test.test_mathspec_constraints import network  # noqa: F401

pytestmark = pytest.mark.datarecord


def weather_year(n: pypsa.Network, years: int, path: Path) -> str:
    ds = n.export_to_netcdf()
    timesteps = pd.DatetimeIndex(ds.snapshots_timestep.values)
    ds["snapshots_timestep"] = ("snapshots", timesteps + pd.DateOffset(years=years))
    ds.to_netcdf(path)
    return str(path)


def test_weather_years_are_written_one_network_at_a_time(
    network: pypsa.Network,  # noqa: F811
    tmp_path: Path,
) -> None:
    from datarecord import Workspace
    from datarecord.tools.pypsa import PyPSA

    from scripts.build_datarecord import write_weather_years

    other = network.copy()
    other.remove("Generator", "b0 gas-2040")
    other.generators.loc["b0 gas", "p_max_pu"] = 0.7
    paths = {
        "wy2013": weather_year(network, 0, tmp_path / "wy2013.nc"),
        "wy2014": weather_year(other, 1, tmp_path / "wy2014.nc"),
    }
    loaded: list[weakref.ref] = []

    def load(path: str) -> pypsa.Network:
        gc.collect()
        assert not any(ref() is not None for ref in loaded)
        n = pypsa.Network(path)
        loaded.append(weakref.ref(n))
        return n

    ws = Workspace()
    uri = str(tmp_path / "record")
    write_weather_years(ws, paths, load, uri, seed=None)
    record = ws.at(uri)

    assert record.dimensions["weather_year"].df().weather_year.tolist() == list(paths)
    built = {label: PyPSA.build(record.select(weather_year=label)) for label in paths}
    padded = built["wy2014"].generators.loc["b0 gas-2040"]
    assert (padded.p_nom, padded.p_nom_extendable) == (0.0, False)
    p_max_pu = {label: n.generators_t.p_max_pu["b0 gas"] for label, n in built.items()}
    assert (p_max_pu["wy2013"] == 1.0).all() and (p_max_pu["wy2014"] == 0.7).all()
