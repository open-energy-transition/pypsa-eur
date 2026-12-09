# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT

from pathlib import Path

import pandas as pd
import pypsa
import pytest

from test.test_mathspec_constraints import network  # noqa: F401

pytestmark = pytest.mark.datarecord


@pytest.mark.parametrize(
    ("attribute", "dim", "carrier_of", "carrier"),
    [
        ("p_nom_max", "entity", "carrier", "solar-hsat"),
        ("p_max_pu", "entity", "carrier", "solar"),
        ("constant", "global_constraint", "carrier_attribute", "solar"),
    ],
)
def test_scenario_patch_scales_the_labels_of_a_carrier(
    network: pypsa.Network,  # noqa: F811
    tmp_path: Path,
    attribute: str,
    dim: str,
    carrier_of: str,
    carrier: str,
) -> None:
    from datarecord import RecordLike, Workspace
    from datarecord.tools.pypsa import PyPSA

    from scripts.solve_datarecord import scenario_patch

    ws = Workspace()
    record = ws.write(PyPSA.to_datarecord(network, ws.con), str(tmp_path / "record"))
    patched = scenario_patch(record, [(attribute, [carrier], 0.5)])

    def total(r: RecordLike) -> pd.Series:
        return r.attributes[attribute].df().groupby(dim).value.sum()

    before = total(record)
    carriers = record.properties[dim].df().set_index(dim)[carrier_of]
    scaled = carriers.reindex(before.index) == carrier
    assert scaled.any()
    assert total(patched).to_dict() == pytest.approx(
        before.where(~scaled, before * 0.5).to_dict()
    )
