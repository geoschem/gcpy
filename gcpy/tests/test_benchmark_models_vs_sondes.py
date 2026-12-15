"""
Unit tests for gcpy/benchmark/modules/benchmark_models_vs_sondes.py
"""
import numpy as np
import xarray as xr
import gcpy.benchmark.modules.benchmark_models_vs_sondes as bms


def _ds(value, units):
    da = xr.DataArray(np.array([value]), dims="x", attrs={"units": units})
    return xr.Dataset({"SpeciesConcVV_O3": da})


def test_model_data_scaled_to_ppbv_only_from_mol_mol(monkeypatch):
    # Regression test: the data used to be multiplied by 1e9 whatever
    # its units, and the units attribute was left unchanged.
    monkeypatch.setattr(bms, "read_ref_and_dev",
        lambda *a, **k: (_ds(2.0e-8, "mol mol-1"), _ds(30.0, "ppbv")))
    ref, dev = bms.get_ref_and_dev_model_data("ref.nc", "dev.nc")

    assert np.allclose(ref.values, 20.0)
    assert ref.attrs["units"] == "ppbv"
    assert np.allclose(dev.values, 30.0)   # already ppbv: untouched


def test_varname_is_passed_to_plot_the_data(monkeypatch, tmp_path):
    # Regression test: varname was never forwarded, so the output was
    # always named models_vs_sondes.O3.pdf.
    site_file = tmp_path / "sites.csv"
    site_file.write_text("site\nA\n")
    calls = []
    monkeypatch.setattr(bms, "get_obs_ozone_data", lambda f: None)
    monkeypatch.setattr(bms, "get_ref_and_dev_model_data",
                        lambda *a, **k: (None, None))
    monkeypatch.setattr(bms, "plot_the_data",
                        lambda *a, **k: calls.append((a, k)))

    bms.make_benchmark_models_vs_sondes_plots(
        "obs.csv", str(site_file), "ref.nc", "Ref", "dev.nc", "Dev",
        dst=str(tmp_path / "out"), varname="SpeciesConcVV_NO2",
    )

    # Compare only the string arguments: one of the others is a
    # DataFrame, whose == comparison has no single truth value.
    args, kwargs = calls[0]
    strings = [x for x in list(args) + list(kwargs.values())
               if isinstance(x, str)]
    assert "SpeciesConcVV_NO2" in strings
