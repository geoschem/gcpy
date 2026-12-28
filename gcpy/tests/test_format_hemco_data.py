"""
Unit tests for gcpy/community/format_hemco_data.py
"""
import numpy as np
import pytest
import xarray as xr
from gcpy.community.format_hemco_data import \
    format_hemco_dimensions, format_hemco_variable, save_hemco_netcdf


LAT = [-60.0, 0.0, 60.0]
LON = [-180.0, -90.0, 0.0, 90.0]
LEV = [1.0, 2.0]


def make_dataset(lat="lat", lon="lon", lev="lev", lat_vals=None, lon_vals=None):
    """
    Returns a small dataset with the given dimension (and coordinate) names.
    """
    lat_vals = LAT if lat_vals is None else lat_vals
    lon_vals = LON if lon_vals is None else lon_vals
    shape = (len(LEV), len(lat_vals), len(lon_vals))
    return xr.Dataset(
        {"NO": ((lev, lat, lon), np.arange(np.prod(shape)).reshape(shape))},
        coords={lat: lat_vals, lon: lon_vals, lev: LEV},
    )


@pytest.mark.filterwarnings("ignore:Neither lev_formula_terms")
@pytest.mark.parametrize("names", [
    ("lat", "lon", "lev"),
    ("latitude", "longitude", "level"),
    ("LAT", "LON", "LEV"),
    ("Latitude", "Longitude", "Level"),
])
def test_coordinates_are_renamed_with_dimensions(names, tmp_path):
    """
    The saved file must have lat, lon, and lev coordinate variables with
    the original values, whatever the dimensions were originally called.
    """
    dset = format_hemco_dimensions(make_dataset(*names))
    dset = format_hemco_variable(dset, "NO", long_name="NO", units="kg/m2/s")
    save_hemco_netcdf(dset, str(tmp_path), "test.nc")

    with xr.open_dataset(tmp_path / "test.nc") as saved:
        assert set(saved.coords) == {"time", "lev", "lat", "lon"}
        assert saved["NO"].dims == ("time", "lev", "lat", "lon")
        np.testing.assert_array_equal(saved["lat"], LAT)
        np.testing.assert_array_equal(saved["lon"], LON)
        np.testing.assert_array_equal(saved["lev"], LEV)
        assert saved["lat"].attrs["units"] == "degrees_north"
        assert saved["lon"].attrs["units"] == "degrees_east"
        assert saved["lev"].attrs["positive"] == "up"
        np.testing.assert_array_equal(
            saved["NO"].isel(time=0), make_dataset()["NO"]
        )


@pytest.mark.parametrize("name", ["lat", "latitude"])
def test_decreasing_latitude_raises(name):
    """
    Latitudes ordered from north to south must be rejected.
    """
    dset = make_dataset(lat=name, lat_vals=LAT[::-1])
    with pytest.raises(ValueError, match="lat is not monotonically"):
        format_hemco_dimensions(dset)


@pytest.mark.parametrize("name", ["lon", "longitude"])
def test_unsorted_longitude_raises(name):
    """
    Longitudes converted to 0..360 without being sorted must be rejected.
    """
    dset = make_dataset(lon=name, lon_vals=[180.0, 270.0, 0.0, 90.0])
    with pytest.raises(ValueError, match="lon is not monotonically"):
        format_hemco_dimensions(dset)
