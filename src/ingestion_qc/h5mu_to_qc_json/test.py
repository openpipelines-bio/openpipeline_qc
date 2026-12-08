import pytest
import os
import json
import sys
import numpy as np
import pandas as pd
import mudata as mu

## VIASH START
meta = {
    "resources_dir": "resources_test",
    "executable": "./target/executable/ingestion_qc/h5mu_to_qc_json/h5mu_to_qc_json"
}
## VIASH END


def test_cellranger_execution(run_component, tmp_path):
    output_json_path = tmp_path / "output.json"
    output_reporting_json_path = tmp_path / "output_reporting.json"

    run_component(
        [
            "--input", meta["resources_dir"] + "/resources_test/cellranger/10x_5k_anticmv/5k_human_antiCMV_T_TBNK_connect_10k.h5mu",
            "--input", meta["resources_dir"] + "/resources_test/cellranger/10x_5k_anticmv/5k_human_antiCMV_T_TBNK_connect_10k.h5mu",
            "--ingestion_method", "cellranger_multi",
            "--output", output_json_path,
            "--output_reporting_json", output_reporting_json_path
        ]
    )

    assert os.path.exists(output_json_path), "Output file was not created"

    with open(output_json_path, "r") as f:
        output_json_dict = json.load(f)

    assert output_json_dict.keys() == {"cell_rna_stats", "sample_summary_stats", "metrics_cellranger_stats"}

    column_names_cell = [col["name"] for col in output_json_dict["cell_rna_stats"]["columns"]]
    expected_column_names = [
        "sample_id", "total_counts", "num_nonzero_vars",
        "fraction_mitochondrial",  "fraction_ribosomal",
        "cellbender_background_fraction", "cellbender_cell_probability",
        "cellbender_cell_size", "cellbender_droplet_efficiency",
        "donor_id", "cell_type", "batch", "condition"
        ]

    assert np.all([column in column_names_cell for column in expected_column_names])

    for key in output_json_dict.keys():
        assert output_json_dict[key].keys() == {"num_rows", "num_cols", "min_total_counts", "min_num_nonzero_vars", "columns"}
        for col in output_json_dict[key]["columns"]:
            assert {"name", "dtype", "data"}.issubset(col.keys())


def test_set_filters(run_component, tmp_path):
    output_json_path = tmp_path / "output.json"
    output_reporting_json_path = tmp_path / "output_reporting.json"

    run_component(
        [
            "--input", meta["resources_dir"] + "/resources_test/cellranger/10x_5k_anticmv/5k_human_antiCMV_T_TBNK_connect_10k.h5mu",
            "--input", meta["resources_dir"] + "/resources_test/cellranger/10x_5k_anticmv/5k_human_antiCMV_T_TBNK_connect_10k.h5mu",
            "--ingestion_method", "cellranger_multi",
            "--output", output_json_path,
            "--output_reporting_json", output_reporting_json_path,
            "--obs_sample_id", "sample_id",
            "--obs_total_counts", "total_counts",
            "--obs_num_nonzero_vars", "num_nonzero_vars",
            "--obs_fraction_mitochondrial", "fraction_mitochondrial",
            "--obs_fraction_ribosomal", "fraction_ribosomal",
            "--min_total_counts", "20",
            "--min_num_nonzero_vars", "20",
            "--obs_metadata", "cell_type"
        ]
    )

    assert os.path.exists(output_json_path), "Output file was not created"

    with open(output_json_path, "r") as f:
        output_json_dict = json.load(f)

    assert output_json_dict.keys() == {"cell_rna_stats", "sample_summary_stats", "metrics_cellranger_stats"}

    column_names = [col["name"] for col in output_json_dict["cell_rna_stats"]["columns"]]
    expected_column_names = [
        "sample_id", "total_counts", "num_nonzero_vars",
        "fraction_mitochondrial",  "fraction_ribosomal",
        "cellbender_background_fraction", "cellbender_cell_probability",
        "cellbender_cell_size", "cellbender_droplet_efficiency",
        "cell_type"
        ]
    unexpected_column_names = ["batch", "condition", "donor_id"]
    assert np.all([column in column_names for column in expected_column_names])
    assert np.all([column not in column_names for column in unexpected_column_names])
    for key in output_json_dict.keys():
        assert output_json_dict[key].keys() == {"num_rows", "num_cols", "min_total_counts", "min_num_nonzero_vars", "columns"}
        for col in output_json_dict[key]["columns"]:
            assert {"name", "dtype", "data"}.issubset(col.keys())

    total_counts = next(col for col in output_json_dict["cell_rna_stats"]["columns"] if col["name"] == "total_counts")
    assert min(total_counts["data"]) >= 20

    num_nonzero_vars = next(col for col in output_json_dict["cell_rna_stats"]["columns"] if col["name"] == "num_nonzero_vars")
    assert min(num_nonzero_vars["data"]) >= 20


def test_xenium_execution(run_component, tmp_path):
    output_json_path = tmp_path / "output.json"
    output_reporting_json_path = tmp_path / "output_reporting.json"

    run_component(
        [
            "--input", meta["resources_dir"] + "/resources_test/xenium/Prime_Mouse_Ileum_tiny/Prime_Mouse_Ileum_tiny.h5mu",
            "--input", meta["resources_dir"] + "/resources_test/xenium/Prime_Mouse_Ileum_tiny/Prime_Mouse_Ileum_tiny.h5mu",
            "--ingestion_method", "xenium",
            "--min_num_nonzero_vars", "1",
            "--output", output_json_path,
            "--output_reporting_json", output_reporting_json_path
        ]
    )

    assert os.path.exists(output_json_path), "Output file was not created"

    with open(output_json_path, "r") as f:
        output_json_dict = json.load(f)

    assert output_json_dict.keys() == {"cell_rna_stats", "sample_summary_stats"}
    assert "metrics_cellranger_stats" not in output_json_dict.keys()

    column_names_cell = [col["name"] for col in output_json_dict["cell_rna_stats"]["columns"]]
    expected_column_names = [
        "sample_id", "total_counts", "num_nonzero_vars",
        "fraction_mitochondrial",  "fraction_ribosomal",
        "cell_area", "nucleus_ratio",
        "x_coord", "y_coord", "cell_id", "segmentation_method", "region"
        ]
    assert np.all([column in column_names_cell for column in expected_column_names])

    for key in output_json_dict.keys():
        assert output_json_dict[key].keys() == {"num_rows", "num_cols", "min_total_counts", "min_num_nonzero_vars", "columns"}
        for col in output_json_dict[key]["columns"]:
            assert {"name", "dtype", "data"}.issubset(col.keys())


def test_cosmx_execution(run_component, tmp_path):
    output_json_path = tmp_path / "output.json"
    output_reporting_json_path = tmp_path / "output_reporting.json"

    run_component(
        [
            "--input", meta["resources_dir"] + "/resources_test/cosmx/SMI_Lung5/Lung5_Rep1_tiny.h5mu",
            "--input", meta["resources_dir"] + "/resources_test/cosmx/SMI_Lung5/Lung5_Rep2_tiny.h5mu",
            "--ingestion_method", "cosmx",
            "--min_num_nonzero_vars", "1",
            "--output", output_json_path,
            "--output_reporting_json", output_reporting_json_path
        ]
    )

    assert os.path.exists(output_json_path), "Output file was not created"

    with open(output_json_path, "r") as f:
        output_json_dict = json.load(f)

    assert output_json_dict.keys() == {"cell_rna_stats", "sample_summary_stats"}
    assert "metrics_cellranger_stats" not in output_json_dict.keys()

    column_names_cell = [col["name"] for col in output_json_dict["cell_rna_stats"]["columns"]]
    expected_column_names = [
        "sample_id", "total_counts", "num_nonzero_vars",
        "fraction_mitochondrial",  "fraction_ribosomal",
        "Area", "AspectRatio",
        "Mean.DAPI", "Mean.MembraneStain",
        "x_coord", "y_coord", "fov"
        ]
    assert np.all([column in column_names_cell for column in expected_column_names])

    for key in output_json_dict.keys():
        assert output_json_dict[key].keys() == {"num_rows", "num_cols", "min_total_counts", "min_num_nonzero_vars", "columns"}
        for col in output_json_dict[key]["columns"]:
            assert {"name", "dtype", "data"}.issubset(col.keys())


@pytest.mark.parametrize("obs_metadata", [None, ["meta_with_missing", "meta_int_ordered"]])
def test_metadata_categories(run_component, tmp_path, obs_metadata):
    input_path = tmp_path / "input.h5mu"
    output_json_path = tmp_path / "output.json"
    output_reporting_json_path = tmp_path / "output_reporting.json"

    mdata = mu.read_h5mu(meta["resources_dir"] + "/resources_test/cellranger/10x_5k_anticmv/5k_human_antiCMV_T_TBNK_connect_10k.h5mu")
    obs = mdata.mod["rna"].obs
    values = ["a", "b", None]
    obs["meta_with_missing"] = pd.Categorical([values[i % len(values)] for i in range(obs.shape[0])])
    int_values = [2, 10, 1]
    obs["meta_int_ordered"] = pd.Categorical(
        [int_values[i % len(int_values)] for i in range(obs.shape[0])],
        categories=int_values,
    )
    mdata.write_h5mu(input_path)

    args = [
        "--input", input_path,
        "--ingestion_method", "cellranger_multi",
        "--output", output_json_path,
        "--output_reporting_json", output_reporting_json_path
    ]
    if obs_metadata:
        args += ["--obs_metadata", ";".join(obs_metadata)]
    run_component(args)

    with open(output_json_path, "r") as f:
        output_json_dict = json.load(f)

    columns = {col["name"]: col for col in output_json_dict["cell_rna_stats"]["columns"]}
    assert "meta_with_missing" in columns
    column = columns["meta_with_missing"]
    assert column["dtype"] == "categorical"
    assert set(column["categories"]) == {"a", "b", "nan"}
    assert min(column["data"]) >= 0, "Missing values should be stored as the 'nan' category"

    assert "meta_int_ordered" in columns
    column = columns["meta_int_ordered"]
    assert column["dtype"] == "categorical"
    assert column["categories"] == ["2", "10", "1"], "Category order should be kept, with categories as strings"


if __name__ == "__main__":
    sys.exit(pytest.main([__file__]))
