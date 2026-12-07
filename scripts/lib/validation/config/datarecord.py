# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT

"""
Datarecord configuration.

See docs in https://pypsa-eur.readthedocs.io/en/latest/configuration/#datarecord_cf
"""

from pydantic import Field, model_validator

from scripts.lib.validation.config._base import ConfigModel


class DatarecordConfig(ConfigModel):
    """Configuration for `datarecord` settings."""

    weather_years: dict[str, str] = Field(
        default_factory=dict,
        description="Weather year labels of the datarecord, each mapped to the run of ``run: scenarios`` whose composed network fills it. With entries, ``build_datarecord`` writes the runs' networks as one record over a ``weather_year`` dimension. Each weather year keeps its own static data and time series.",
        examples=[{"wy2010": "my-run-wy2010", "wy2013": "my-run-wy2013"}],
    )
    reference_weather_year: str = Field(
        "",
        description="Weather year label whose run gives the shapes and the order of the components. Every weather year keeps its own timesteps.",
    )

    @model_validator(mode="after")
    def check_reference_weather_year(self):
        if self.weather_years and self.reference_weather_year not in self.weather_years:
            raise ValueError(
                f"datarecord.reference_weather_year '{self.reference_weather_year}' is not one of datarecord.weather_years {list(self.weather_years)}."
            )
        return self
