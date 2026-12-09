# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT
"""
Exports the network handed to the solver as a datarecord.

Reads the composed network of one planning horizon, applies the preparation
that `solve_network` applies before it builds the model, and writes the
network as a standalone datarecord with `datarecord.tools.pypsa.PyPSA`.
The shapes are set here only, since not every composed network carries
them: the clustered onshore and offshore regions on the buses, and the
country and offshore shapes on a `country` dim that `bus.country` refers to
(`set_shapes`).
Custom constraints of `solve_network` are not exported: a solve of the record
uses PyPSA's own math.
With `datarecord: weather_years`, the script reads the composed network of
one run per weather year and writes them as one record with a `weather_year`
dim (`stack_weather_years`). `snapshot` is over
`(period, weather_year, timestep)`, so each weather year keeps its own
timesteps. A value over no snapshot that differs between weather years, such
as a `p_nom_max`, is over the `weather_year` dim. A value the weather years
agree on is written once. A component only some weather years hold is added
to the others at zero capacity, and every component takes the order of the
reference weather year (`align_components`).
A static value of a series attribute that differs between weather years, such
as a nuclear `p_max_pu`, becomes a constant series (`vary_as_series`).
Noisy costs are added after the components are aligned, from one seed, so
every weather year holds the same noise.
`PyPSA.build(record.select(weather_year=label))` builds the network of one
weather year from the record. Weather years currently need perfect foresight,
since the record is stacked from multi-period networks only.

The script needs the `datarecord` pixi environment:
`pixi run -e datarecord snakemake -c2 build_datarecord`.
"""

import logging
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass
from functools import reduce
from pathlib import Path
from tempfile import TemporaryDirectory

import geopandas as gpd
import numpy as np
import pandas as pd
import pypsa
from datarecord import (
    Dimension,
    Flags,
    LazyRelations,
    RecordLike,
    Relations,
    Schema,
    Workspace,
)
from datarecord.resolve.fold import Fold
from datarecord.tools.pypsa import PERIOD, SNAPSHOT, TIMESTEP, PyPSA
from duckdb import CaseExpression as case
from duckdb import ColumnExpression as col
from duckdb import ConstantExpression as lit
from duckdb import DuckDBPyConnection, DuckDBPyRelation
from duckdb import FunctionExpression as func

from scripts._helpers import configure_logging, set_scenario_config
from scripts.solve_network import add_noisy_costs, prepare_network

logger = logging.getLogger(__name__)

STUDY_REGION = "EU"
WEATHER_YEAR = "weather_year"


def set_shapes(n: pypsa.Network, inputs) -> None:
    """
    Replace the network's shapes with the bus regions and the country shapes.

    Bus regions are `Bus` shapes of type `onshore` and `offshore`. Country and
    offshore shapes are shapes of the component `country`, which the record
    holds as a `country` dim, with the same two types. Where a bus names the
    study region `EU`, it gets the dissolve of every country's shape of each
    type. A `bus.country` naming no country shape is dropped, since the record
    refers `bus.country` to the `country` dim.
    """
    n.remove("Shape", n.shapes.index)
    sources = {
        ("Bus", "onshore"): inputs.onshore_regions,
        ("Bus", "offshore"): inputs.offshore_regions,
        ("country", "onshore"): inputs.country_shapes,
        ("country", "offshore"): inputs.offshore_shapes,
    }
    for (component, which), path in sources.items():
        shapes = gpd.read_file(path).to_crs(n.crs)
        if component == "country" and (n.buses.country == STUDY_REGION).any():
            region = gpd.GeoDataFrame(
                {"name": [STUDY_REGION]}, geometry=[shapes.union_all()], crs=n.crs
            )
            shapes = pd.concat([shapes, region], ignore_index=True)
        n.add(
            "Shape",
            f"{component} " + shapes.name + f" {which}",
            geometry=shapes.geometry.values,
            idx=shapes.name.values,
            component=component,
            type=which,
        )
    named = n.c.Shape.static.query("component == 'country'").idx
    unknown = n.buses.country.notna() & ~n.buses.country.isin(named)
    if unknown.any():
        logger.warning(
            f"Dropping bus countries without a country shape: "
            f"{sorted(n.buses.country[unknown].unique())}."
        )
    n.buses.loc[unknown, "country"] = np.nan


def component_rows(networks: dict[str, pypsa.Network]) -> dict[str, pd.DataFrame]:
    """
    Return the static rows of each component any network holds, in the order of the first.

    A row keeps the static data of the first network holding it.
    """
    first = next(iter(networks.values()))
    union = {}
    for c in first.components:
        rows = pd.concat([n.c[c.name].static for n in networks.values()])
        union[c.name] = rows[~rows.index.duplicated()]
        for label, n in networks.items():
            missing = union[c.name].index.difference(n.c[c.name].static.index)
            if not missing.empty:
                logger.info(
                    f"Padding weather year '{label}' with {c.list_name} {list(missing)} at zero capacity."
                )
    return union


def align_components(n: pypsa.Network, union: dict[str, pd.DataFrame]) -> None:
    """
    Give the network the components of `union`, in its order.

    A component the network lacks is added at zero capacity and not
    extendable, so the padding cannot change a solve.
    """
    for c in n.components:
        rows = union[c.name]
        missing = rows.index.difference(c.static.index)
        if not missing.empty:
            inputs = rows.columns.difference(c.attrs.index[c.attrs.status == "Output"])
            padded = rows.loc[missing, inputs].copy()
            for nom in padded.columns.intersection(["p_nom", "s_nom", "e_nom"]):
                padded[[nom, f"{nom}_min", f"{nom}_max"]] = 0.0
                padded[f"{nom}_extendable"] = False
            n.add(c.name, missing, **padded.to_dict("series"))
        c.static = c.static.loc[rows.index]


def series_values(
    networks: Sequence[pypsa.Network],
) -> dict[tuple[str, str], pd.Series]:
    """
    Return the static values of the first network where networks differ on a series attribute.

    Keys are the component and the attribute.
    """
    first = networks[0]
    differing = {}
    for c in first.components:
        varying = c.attrs.index[c.attrs.varying].intersection(c.static.columns)
        for attr in varying:
            values = pd.concat([n.c[c.name].static[attr] for n in networks], axis=1)
            names = values.index[values.nunique(axis=1) > 1]
            if names.empty:
                continue
            differing[c.name, attr] = c.static.loc[names, attr]
            logger.info(
                f"Moved `{attr}` of {c.list_name} {list(names)} into series, as it differs between weather years."
            )
    return differing


def vary_as_series(
    n: pypsa.Network, differing: dict[tuple[str, str], pd.Series]
) -> None:
    """
    Move the static values of `differing` into series.

    The network gets a constant series of its own static value, and then
    holds the static value of `differing`, since the record holds one static
    value across the networks.
    """
    for (component, attr), reference in differing.items():
        comp = n.c[component]
        series = comp.dynamic[attr]
        new = reference.index.difference(series.columns)
        constant = pd.DataFrame(
            np.tile(comp.static.loc[new, attr].to_numpy(), (len(n.snapshots), 1)),
            index=n.snapshots,
            columns=new,
        )
        comp.dynamic[attr] = pd.concat([series, constant], axis=1)
        comp.static.loc[reference.index, attr] = reference


@dataclass(frozen=True)
class WeatherYearsRecord:
    """
    The records of one network per weather year, presented as one record.

    A `datarecord.RecordLike`, which `datarecord.Workspace.write` writes.
    """

    schema: Schema
    con: DuckDBPyConnection
    dimensions: Relations
    properties: Relations
    attributes: Relations

    def flags(self, **categories: str | Sequence[str]) -> dict[str, Flags]:
        """Return the dims each attribute's rows use, read as one layer."""
        return Fold.as_one_layer(self).flags(**categories)


def layout(record: RecordLike) -> tuple[dict, list[list[str]]]:
    """Return the schema of a record without its `meta`, and the names of its relations."""
    names = [list(record.dimensions), list(record.properties), list(record.attributes)]
    return record.schema.model_dump(exclude={"meta"}), names


def alike(rels: Iterable[DuckDBPyRelation]) -> bool:
    """Return whether every relation has the rows of the first, in its order."""
    first, *rest = [rel.df() for rel in rels]
    return all(frame.equals(first) for frame in rest)


def weather_years_schema(schema: Schema, differing: set[str]) -> Schema:
    """
    Add the `weather_year` dim to the schema of one weather year.

    `weather_year` becomes a coordinate of `snapshot` and a dim of each
    attribute in `differing`. A layer may patch it value by value (`partial`).
    """
    if list(schema.over(SNAPSHOT)) != [PERIOD, TIMESTEP]:
        msg = (
            f"The networks are not multi-period, so `{SNAPSHOT}` has no `{PERIOD}`. "
            "Set `foresight: perfect` to write weather years."
        )
        raise ValueError(msg)
    snapshot = Dimension(
        over=[PERIOD, WEATHER_YEAR, TIMESTEP],
        description="A timestep of a weather year in its period.",
    )
    weather_year = Dimension(dtype="str", description="A year of weather data.")
    attributes = dict(schema.attributes)
    for attr in differing:
        dims = attributes[attr].dims | {WEATHER_YEAR}
        attributes[attr] = attributes[attr].model_copy(update={"dims": dims})
    dimensions = {WEATHER_YEAR: weather_year, **schema.dimensions, SNAPSHOT: snapshot}
    fields = schema.model_dump() | {
        "dimensions": dimensions,
        "attributes": attributes,
        "partial": schema.partial | {WEATHER_YEAR},
    }
    return Schema(**fields)


def at_weather_year(
    rel: DuckDBPyRelation, label: str, schema: Schema
) -> DuckDBPyRelation:
    """Return `rel` with `label` as the weather year of each snapshot; a row at no snapshot stays at none."""
    snapshot = col(SNAPSHOT)
    fields = [
        lit(label) if f == WEATHER_YEAR else snapshot[f] for f in schema.over(SNAPSHOT)
    ]
    struct = func("row", *fields).cast(schema.duck_type(schema.dimensions[SNAPSHOT]))
    located = case(snapshot.isnotnull(), struct).alias(SNAPSHOT)
    return rel.project(*(located if c == SNAPSHOT else col(c) for c in rel.columns))


def over_weather_year(
    rel: DuckDBPyRelation, label: str, columns: Sequence[str]
) -> DuckDBPyRelation:
    """Return `columns` of `rel`, with `label` as the `weather_year` of every row."""
    labelled = lit(label).alias(WEATHER_YEAR)
    return rel.project(*(labelled if c == WEATHER_YEAR else col(c) for c in columns))


def stack_weather_years(members: dict[str, RecordLike]) -> WeatherYearsRecord:
    """
    Stack the record of each weather year into one record.

    Each row of a series is at the snapshot of its own weather year, which
    `snapshot` has as a coordinate. A value at no snapshot is written once
    where the weather years agree on it. Where they differ, its attribute is
    over the `weather_year` dim, unless it is a series attribute, whose values
    at no snapshot the record has once. The weather years must also agree on
    every axis and property but `snapshot` and `timestep`.
    """
    reference, first = next(iter(members.items()))
    for label, member in members.items():
        if layout(member) != layout(first):
            msg = (
                f"Weather year '{label}' has other dims, properties or attributes "
                f"than weather year '{reference}'. Build every weather year from "
                "the same configuration."
            )
            raise ValueError(msg)
    names = tuple(first.attributes)
    series = {a for a in names if SNAPSHOT in first.schema.attributes[a].dims}
    timed = col(SNAPSHOT).isnotnull()

    def untimed(attr: str) -> list[DuckDBPyRelation]:
        rels = [m.attributes[attr] for m in members.values()]
        rels = [rel.filter(~timed) for rel in rels] if attr in series else rels
        return [rel.order(", ".join(f'"{c}"' for c in rel.columns)) for rel in rels]

    differing = {a for a in names if not alike(untimed(a))}
    if differing & series:
        msg = (
            f"The weather years have different values of {sorted(differing & series)} "
            "at no snapshot, which the record has once. Move them into series "
            "(`vary_as_series`)."
        )
        raise ValueError(msg)
    schema = weather_years_schema(first.schema, differing)

    def axis(held: dict[str, DuckDBPyRelation], dim: str) -> DuckDBPyRelation:
        if dim == SNAPSHOT:
            rels = [at_weather_year(rel, label, schema) for label, rel in held.items()]
            return reduce(DuckDBPyRelation.union, rels)
        if dim == TIMESTEP:
            return reduce(DuckDBPyRelation.union, held.values())
        if not alike(held.values()):
            msg = (
                f"The weather years have different labels or properties of `{dim}`, "
                "which the record has once. Give every weather year the same ones."
            )
            raise ValueError(msg)
        return held[reference]

    def placed(attr: str, label: str, rel: DuckDBPyRelation) -> DuckDBPyRelation:
        if attr in differing:
            return over_weather_year(rel, label, schema.long_columns_for(attr))
        own = rel if label == reference else rel.filter(timed)
        return at_weather_year(own, label, schema)

    def attribute(attr: str) -> DuckDBPyRelation:
        if attr not in differing | series:
            return first.attributes[attr]
        rels = [placed(attr, label, m.attributes[attr]) for label, m in members.items()]
        return reduce(DuckDBPyRelation.union, rels)

    weather_years = first.con.from_df(pd.DataFrame({WEATHER_YEAR: list(members)}))
    dimensions = {
        d: axis({label: m.dimensions[d] for label, m in members.items()}, d)
        for d in first.dimensions
    }
    properties = {
        s: axis({label: m.properties[s] for label, m in members.items()}, s)
        for s in first.properties
    }
    return WeatherYearsRecord(
        schema=schema,
        con=first.con,
        dimensions={WEATHER_YEAR: weather_years, **dimensions},
        properties=properties,
        attributes=LazyRelations(names, attribute),
    )


def write_weather_years(
    ws: Workspace,
    paths: dict[str, str],
    load: Callable[[str], pypsa.Network],
    uri: str,
    seed: int | None,
) -> None:
    """
    Write the network of each weather year as one record at `uri`, holding one network at a time.

    `paths` maps each weather year to its network, the reference first, and
    `load` reads one. A first pass reads the static data of every weather
    year, a second writes each weather year's record next to `uri`, from
    which the record is stacked. With a `seed`, each network gets noisy
    costs from it.
    """

    def aligned(n: pypsa.Network, union: dict[str, pd.DataFrame]) -> pypsa.Network:
        align_components(n, union)
        if seed is not None:
            np.random.seed(seed)
            add_noisy_costs(n)
        return n

    def static(path: str) -> pypsa.Network:
        n = load(path)
        return n.copy(snapshots=n.snapshots[:1])

    static_attrs = {label: static(path) for label, path in paths.items()}
    union = component_rows(static_attrs)
    differing = series_values([aligned(n, union) for n in static_attrs.values()])
    del static_attrs

    def member(path: str, at: Path) -> RecordLike:
        n = aligned(load(path), union)
        vary_as_series(n, differing)
        return ws.write(PyPSA.to_datarecord(n, ws.con), str(at))

    parent = Path(uri).parent
    parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=parent) as tmp:
        members = {
            label: member(path, Path(tmp, label)) for label, path in paths.items()
        }
        ws.write(stack_weather_years(members), uri)


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake(
            "build_datarecord",
            configfiles="config/test/config.preaggregated.yaml",
            horizon=2050,
        )
    configure_logging(snakemake)  # pylint: disable=E0606
    set_scenario_config(snakemake)

    solve_opts = snakemake.params.solving["options"]
    weather_years = snakemake.params.weather_years
    seed = solve_opts.get("seed", 123)
    noisy_costs = bool(weather_years) and solve_opts.get("noisy_costs")

    def load(path: str) -> pypsa.Network:
        n = pypsa.Network(path)
        np.random.seed(seed)
        prepare_network(
            n,
            config=snakemake.config,
            solve_opts=solve_opts | {"noisy_costs": False}
            if noisy_costs
            else solve_opts,
            foresight=snakemake.params.foresight,
            planning_horizons=snakemake.wildcards.horizon,
            co2_sequestration_potential=snakemake.params.co2_sequestration_potential,
            limit_max_growth=snakemake.params.sector["limit_max_growth"],
            rolling_horizon=solve_opts["rolling_horizon"],
        )
        for c in n.components[["Bus", "Line", "Link"]]:
            flags = c.static.columns.intersection(["under_construction", "underground"])
            c.static[flags] = c.static[flags].fillna(False).astype(bool)
        set_shapes(n, snakemake.input)
        return n

    ws = Workspace()
    if weather_years:
        write_weather_years(
            ws,
            dict(zip(weather_years, snakemake.input.networks)),
            load,
            snakemake.output.directory,
            seed if noisy_costs else None,
        )
    else:
        network = load(snakemake.input.networks[0])
        ws.write(PyPSA.to_datarecord(network, ws.con), snakemake.output.directory)
    logger.info(f"Wrote the datarecord to {snakemake.output.directory}.")
