from mosaic.config import (
    ASSAYS,
    EXPERIMENTS,
    LONG_SCHEMA,
    _parse_experiment_name,
    experiment_dir,
)


def test_assays_have_expected_keys():
    assert set(ASSAYS) == {"proteomics_wc", "proteomics_pm", "rnaseq", "glycan"}


def test_parse_experiment_name_valid():
    exp = _parse_experiment_name("st3gal5_kd_i3a_emma_weir")
    assert exp is not None
    assert exp.key == "st3gal5_kd_i3a_emma_weir"
    assert exp.gene == "ST3GAL5"
    assert exp.perturbation == "kd"
    assert exp.cell_line == "i3A"
    assert exp.first_name == "Emma"
    assert exp.last_name == "Weir"


def test_parse_experiment_name_neurons():
    exp = _parse_experiment_name("b4galnt1_kd_i3n_henry_barrow")
    assert exp is not None
    assert exp.cell_line == "i3N"
    assert exp.gene == "B4GALNT1"


def test_parse_experiment_name_rejects_invalid():
    # Wrong number of tokens
    assert _parse_experiment_name("not_enough_tokens") is None
    assert _parse_experiment_name("too_many_underscore_tokens_here_now_more") is None
    # Unknown perturbation
    assert _parse_experiment_name("gene_xx_i3n_first_last") is None
    # Cell line that doesn't start with i3
    assert _parse_experiment_name("gene_kd_other_first_last") is None


def test_experiments_are_auto_discovered():
    """Whatever EXPERIMENTS contains, every entry must parse cleanly."""
    for key, exp in EXPERIMENTS.items():
        assert _parse_experiment_name(key) is not None, f"unparseable: {key}"
        assert exp.key == key


def test_long_schema_columns():
    assert LONG_SCHEMA == [
        "sample_id",
        "experiment",
        "feature_id",
        "feature_type",
        "value",
        "assay",
    ]


def test_experiment_dir_layout():
    p = experiment_dir("proteomics_pm", "any_experiment_name", "raw")
    assert p.parent.name == "proteomics_pm"
