"""gcf_smallrna: small-RNA report logs written from a route's MuData object (gcfntnu/gcf-multiqc#13).

The fixtures are synthetic logs of the two routes, UNITAS and biocore 2.0, for one matched input (see
fixtures/smallrna/README.md). Both routes must give the same sections; invalid logs stop the run, also without --strict.
"""

import json
from pathlib import Path
import shutil

import pytest

from gcf_multiqc.modules import smallrna
from test_compatibility import render
from test_smallrna_cutadapt import merged_report, run_like_the_workflow

FIXTURES = Path(__file__).parent / "fixtures" / "smallrna"
MODULE = ["gcf_smallrna"]
SECTIONS = ["gcf_smallrna_classes_plot", "gcf_smallrna_lengths_plot", "gcf_smallrna_class_lengths_plot"]
FAMILIES = ["Y RNA", "7SK RNA", "7SL RNA (SRP RNA)", "other misc ncRNA"]


def log(route, sample):
    return json.loads((FIXTURES / route / sample / f"{sample}.smallrna.json").read_text())


def write(folder, payload, name=None):
    folder.mkdir(parents=True, exist_ok=True)
    (folder / (name or f"{payload['sample']}.smallrna.json")).write_text(json.dumps(payload))


def inputs(tmp_path, route):
    folder = tmp_path / "inputs"
    shutil.copytree(FIXTURES / route, folder)
    return folder


def cats(data, plot):
    return data["report_plot_data"][plot]["datasets"][0]["cats"]


OTHER = smallrna.MINOR_LABEL
# The fixtures' plot rows, worked out by hand: rows under 1 % of the filtered reads in both samples are drawn as OTHER.
CLASS_PLOT = {
    "unitas": ["miRNA", "tRNA (nuclear)", "rRNA (nuclear)", "rRNA (mitochondrial)", "Y RNA", OTHER,
               "no annotation (unannotated)"],
    "biocore": ["miRNA", "tRNA (nuclear)", "rRNA (nuclear)", "rRNA (mitochondrial)", "Y RNA", OTHER,
                "no annotation (no feature)", "no annotation (unaligned)"],
}  # fmt: skip
MINOR = {
    "unitas": ["tRNA|mitochondrial", "spike-in", "no annotation|piRNA cluster", "low_complexity"],
    "biocore": ["hairpin|nuclear", "tRNA|mitochondrial", "spike-in", "no annotation|unusable"],
}  # the class rows drawn as OTHER, with the families 7SK, 7SL and other misc ncRNA
LENGTH_PLOT = CLASS_PLOT  # the length plots have the class plot's rows, misc ncRNA by family


def test_labels():
    """Parts are always named, compartments only for a class with rows in both; unclear names are spelt out."""
    split = smallrna.split_classes(["miRNA", "tRNA|nuclear", "tRNA|mitochondrial", "snRNA|nuclear", "hairpin|nuclear"])
    assert split == {"tRNA"}
    assert smallrna.label("low_complexity", split) == "low complexity"
    assert smallrna.label("miRNA", split) == "miRNA"
    assert smallrna.label("tRNA|nuclear", split) == "tRNA (nuclear)"
    assert smallrna.label("tRNA|mitochondrial", split) == "tRNA (mitochondrial)"
    assert smallrna.label("snRNA|nuclear", split) == "snRNA"
    assert smallrna.label("hairpin|nuclear", split) == "miRNA hairpin, not on an arm"
    assert smallrna.label("no annotation|piRNA cluster", split) == "no annotation (piRNA cluster)"
    assert smallrna.label("no annotation|unusable", split) == "no annotation (aligned, not usable)"
    assert smallrna.label(smallrna.FAMILY_KEY + "Y_RNA", split) == "Y RNA"


# The classes of the gcf-workflows class map (smallrna/rules/quant/rna_classes.tsv) and the rows the routes add.
CLASS_MAP = ["hairpin", "tRNA", "rRNA", "snoRNA", "snRNA", "misc ncRNA", "mRNA", "lncRNA", "pseudogene"]
ADDED = ["miRNA", "spike-in", "contaminant", "low_complexity"]
NO_ANNOTATION = ["piRNA cluster", "unannotated", "no feature", "unusable", "unaligned"]


def test_every_class_has_its_own_color():
    """Every class the routes can write has a color of its class, not the fallback, in either compartment."""
    for class_ in CLASS_MAP:
        for part in ("nuclear", "mitochondrial"):
            assert smallrna.color(f"{class_}|{part}") != smallrna.OTHER_COLOR, class_
    for class_id in [*ADDED, *(f"no annotation|{part}" for part in NO_ANNOTATION)]:
        assert class_id in smallrna.COLORS, class_id
    for family in smallrna.FAMILIES:
        assert smallrna.FAMILY_KEY + family in smallrna.COLORS
    assert smallrna.color("other|nuclear") == smallrna.color("other|mitochondrial") == smallrna.OTHER_COLOR
    for route in ("unitas", "biocore"):
        for class_id, _ in log(route, "001")["classes"]:
            assert class_id in smallrna.COLORS, class_id


@pytest.mark.parametrize("route", ["unitas", "biocore"])
def test_both_routes_give_the_same_sections(tmp_path, route):
    data, html, _ = render(tmp_path, inputs(tmp_path, route), MODULE)
    plots = data["report_plot_data"]
    assert [plot for plot in SECTIONS if plot in plots] == SECTIONS
    assert "gcf_smallrna_misc_rna_families_plot" not in plots  # the families are in the class plot
    classes = cats(data, "gcf_smallrna_classes_plot")
    assert [cat["name"] for cat in classes] == CLASS_PLOT[route]
    assert plots["gcf_smallrna_classes_plot"]["p_active"]  # percentages first
    expected = {"unitas": "UNITAS route", "biocore": "biocore 2.0 route"}[route]
    assert "Small RNA quantifier" in html and expected in html
    assert "<td>MultiQC</td>" in html and "<samp>1.35</samp>" in html
    parts = {"unitas": "reads whose only match is a piRNA cluster", "biocore": "none of the read's best alignments"}
    assert parts[route] in html and parts["biocore" if route == "unitas" else "unitas"] not in html
    assert "shown by family" in html


def test_colors_follow_the_class_not_its_position(tmp_path):
    """tRNA (nuclear) is the same color in both routes' reports, whatever its position."""
    colors = {}
    for route in ("unitas", "biocore"):
        data, _, _ = render(tmp_path / route, inputs(tmp_path / route, route), MODULE)
        colors[route] = {cat["name"]: cat["color"] for cat in cats(data, "gcf_smallrna_classes_plot")}
    shared = set(colors["unitas"]) & set(colors["biocore"])
    assert {"miRNA", "tRNA (nuclear)", "rRNA (mitochondrial)", "Y RNA", OTHER} <= shared
    assert all(colors["unitas"][name] == colors["biocore"][name] for name in shared)


@pytest.mark.parametrize("route", ["unitas", "biocore"])
def test_general_statistics(tmp_path, route):
    data, _, _ = render(tmp_path, inputs(tmp_path, route), MODULE)
    stats = data["report_general_stats_data"]["gcf_smallrna"]
    assert sorted(stats) == ["001", "S2"]
    for sample, values in stats.items():
        payload = log(route, sample)
        classes, filtered = dict(payload["classes"]), payload["filtered_reads"]
        no_annotation = sum(n for c, n in payload["classes"] if c.startswith("no annotation|"))
        assert values["mirna_reads"] == classes["miRNA"]
        assert values["percent_mirna"] == pytest.approx(100 * classes["miRNA"] / filtered)
        assert values["percent_no_annotation"] == pytest.approx(100 * no_annotation / filtered)
        assert values["mirna_detected_10"] == payload["mirna_detected"]["10"]
        assert values["mirna_detected_3"] == payload["mirna_detected"]["3"]
        assert values["percent_top10"] == pytest.approx(
            100 * payload["mirna_top10_reads"] / payload["mirna_table_reads"]
        )
        assert values["spikein_reads"] == classes["spike-in"]
        assert values["percent_spikein"] == pytest.approx(100 * classes["spike-in"] / filtered)
    headers = data["report_general_stats_headers"]["gcf_smallrna"]
    assert (
        headers["mirna_detected_10"]["title"] == "# miRNAs"
        and "at least 10 reads" in headers["mirna_detected_10"]["description"]
    )
    assert headers["mirna_detected_3"]["hidden"] is True
    assert "spike-in filter" in headers["spikein_reads"]["description"]


def test_without_spike_ins_there_are_no_spike_in_columns(tmp_path):
    for sample in ("001", "S2"):
        payload = log("biocore", sample)
        spike = dict(payload["classes"])["spike-in"]
        payload["classes"] = [pair for pair in payload["classes"] if pair[0] != "spike-in"]
        payload["filtered_reads"] -= spike
        del payload["lengths"]["spike-in"]
        del payload["spikein_counted_by"]
        write(tmp_path / "inputs" / sample, payload)
    data, _, _ = render(tmp_path, tmp_path / "inputs", MODULE)
    headers = data["report_general_stats_headers"]["gcf_smallrna"]
    assert "spikein_reads" not in headers and "percent_spikein" not in headers


def test_length_overview_accounts_for_every_filtered_read(tmp_path):
    """Every length in the range has a row, and the class shares add up to all filtered reads (100 %)."""
    data, _, _ = render(tmp_path, inputs(tmp_path, "unitas"), MODULE)
    dataset = data["report_plot_data"]["gcf_smallrna_lengths_plot"]["datasets"][0]
    lengths = sorted(int(row.split()[0]) for row in dataset["samples"])
    assert lengths == list(range(lengths[0], lengths[-1] + 1))
    assert sum(sum(cat["data"]) for cat in dataset["cats"]) == pytest.approx(100)
    assert [cat["name"] for cat in dataset["cats"]] == LENGTH_PLOT["unitas"]


def test_small_rows_are_drawn_together(tmp_path):
    """The rows under 1 % in every sample become one row with their reads; the data files keep every class."""
    data, html, _ = render(tmp_path, inputs(tmp_path, "biocore"), MODULE)
    plot = data["report_plot_data"]["gcf_smallrna_classes_plot"]["datasets"][0]
    other = next(cat for cat in plot["cats"] if cat["name"] == OTHER)
    for sample, value in zip(plot["samples"], other["data"]):
        payload = log("biocore", sample)
        classes, families = dict(payload["classes"]), dict(payload["misc_rna_families"])
        expected = sum(classes[c] for c in MINOR["biocore"]) + sum(families[f] for f in ("7SK", "7SL", "other"))
        assert value == pytest.approx(expected)
    assert html.count("groups the following rows") == 1 and "no annotation (aligned, not usable)" in html
    raw = data["report_saved_raw_data"]["multiqc_gcf_smallrna_classes"]["001"]
    assert list(raw) == [class_id for class_id, _ in log("biocore", "001")["classes"]]


def test_grouping_rule():
    """miRNA is never grouped, the class map's `other` always is, and a single small row stays itself."""
    filtered = {"a": 100}
    rows, minor = smallrna.group_minor({"a": [("miRNA", 99.5), ("rRNA|nuclear", 0.5)]}, filtered)
    assert list(rows["a"]) == ["miRNA", "rRNA|nuclear"] and minor == []
    rows, minor = smallrna.group_minor(
        {"a": [("miRNA", 0.5), ("tRNA|nuclear", 89), ("other|nuclear", 5), ("snRNA|nuclear", 0.5), ("spike-in", 5)]},
        filtered,
    )
    assert minor == ["other|nuclear", "snRNA|nuclear"]  # other at 5 %; spike-in at 5 % stays
    assert list(rows["a"]) == ["miRNA", "tRNA|nuclear", smallrna.MINOR, "spike-in"]
    assert rows["a"][smallrna.MINOR] == 5.5 and rows["a"]["miRNA"] == 0.5


def test_class_lengths_are_normalised_and_zero_filled(tmp_path):
    """Within a class each sample's line adds up to 100 %, at every length of the report's range, in every tab."""
    data, _, _ = render(tmp_path, inputs(tmp_path, "biocore"), MODULE)
    plot = data["report_plot_data"]["gcf_smallrna_class_lengths_plot"]
    payloads = [log("biocore", sample) for sample in ("001", "S2")]
    lengths = sorted({int(n) for p in payloads for h in p["lengths"].values() for n in h})
    for dataset in plot["datasets"]:
        for line in dataset["lines"]:
            assert [x for x, _ in line["pairs"]] == list(range(lengths[0], lengths[-1] + 1))
            assert sum(y for _, y in line["pairs"]) == pytest.approx(100)
    assert [dataset["label"] for dataset in plot["datasets"]] == LENGTH_PLOT["biocore"]


def test_length_plots_show_the_misc_ncrna_families(tmp_path):
    """Y RNA has its own length tab, from the family lengths, like its row in the class plot."""
    data, html, _ = render(tmp_path, inputs(tmp_path, "unitas"), MODULE)
    plot = data["report_plot_data"]["gcf_smallrna_class_lengths_plot"]
    y_rna = next(d for d in plot["datasets"] if d["label"] == "Y RNA")
    for line in y_rna["lines"]:
        expected = log("unitas", line["name"])["misc_rna_family_lengths"]["Y_RNA"]
        total = sum(expected.values())
        assert dict(line["pairs"])[30] == pytest.approx(100 * expected["30"] / total)
    assert "misc ncRNA" not in [d["label"] for d in plot["datasets"]]
    assert "shown by family, as in the RNA classes plot" in html


def test_class_lengths_leave_out_samples_with_few_reads_of_the_class(tmp_path):
    """001 gets 3000 hairpin reads (from unaligned), so hairpin has its own tab; S2's 90 are below the minimum of 100."""
    for sample in ("001", "S2"):
        payload = log("biocore", sample)
        if sample == "001":
            classes = dict(payload["classes"])
            scale = (classes["no annotation|unaligned"] - 2900) / classes["no annotation|unaligned"]
            payload["classes"] = [
                [c, 3000 if c == "hairpin|nuclear" else n * scale if c == "no annotation|unaligned" else n]
                for c, n in payload["classes"]
            ]
            payload["lengths"]["hairpin|nuclear"] = {"22": 1500, "24": 1500}
            unaligned = payload["lengths"]["no annotation|unaligned"]
            payload["lengths"]["no annotation|unaligned"] = {k: n * scale for k, n in unaligned.items()}
        write(tmp_path / "inputs" / sample, payload)
    data, _, _ = render(tmp_path, tmp_path / "inputs", MODULE)
    plot = data["report_plot_data"]["gcf_smallrna_class_lengths_plot"]
    hairpin = next(d for d in plot["datasets"] if d["label"] == "miRNA hairpin, not on an arm")
    assert [line["name"] for line in hairpin["lines"]] == ["001"]


def test_raw_data_keep_classes_in_route_order(tmp_path):
    data, _, _ = render(tmp_path, inputs(tmp_path, "biocore"), MODULE)
    raw = data["report_saved_raw_data"]["multiqc_gcf_smallrna_classes"]["001"]
    assert list(raw) == [class_id for class_id, _ in log("biocore", "001")["classes"]]
    assert raw["tRNA|nuclear"] == 16000.25


def test_without_lengths_there_are_no_length_sections(tmp_path):
    for sample in ("001", "S2"):
        payload = log("unitas", sample)
        del payload["lengths"], payload["misc_rna_family_lengths"]
        write(tmp_path / "inputs" / sample, payload)
    data, _, _ = render(tmp_path, tmp_path / "inputs", MODULE)
    plots = data["report_plot_data"]
    assert "gcf_smallrna_lengths_plot" not in plots and "gcf_smallrna_class_lengths_plot" not in plots
    assert "gcf_smallrna_classes_plot" in plots


def test_two_misc_ncrna_classes_keep_a_families_section(tmp_path):
    """The families add up to all misc ncRNA classes, not to one compartment: with two, they get their own plot."""
    for sample in ("001", "S2"):
        payload = log("unitas", sample)
        classes = []
        for class_id, n in payload["classes"]:
            if class_id == "misc ncRNA|nuclear":
                classes += [[class_id, n - 10], ["misc ncRNA|mitochondrial", 10]]
            else:
                classes.append([class_id, n])
        payload["classes"] = classes
        del payload["lengths"], payload["misc_rna_family_lengths"]
        write(tmp_path / "inputs" / sample, payload)
    data, _, _ = render(tmp_path, tmp_path / "inputs", MODULE)
    names = [cat["name"] for cat in cats(data, "gcf_smallrna_classes_plot")]
    assert "misc ncRNA (nuclear)" in names and "Y RNA" not in names  # the 10 mitochondrial reads are in OTHER
    assert [cat["name"] for cat in cats(data, "gcf_smallrna_misc_rna_families_plot")] == FAMILIES


def test_sample_ids_line_up_with_the_cutadapt_reports(tmp_path):
    """One General Statistics row per sample: the log's ID, `001` included, the cutadapt name and the sample sheet."""
    folder = inputs(tmp_path, "unitas")
    for sample in ("001", "S2"):
        report = merged_report()
        report["input"]["path1"] = f"{sample}.fastq"
        (folder / sample / f"{sample}.cutadapt.json").write_text(json.dumps(report))
    sheet = {
        "general_statistics": {
            "plot_type": "generalstats",
            "pconfig": [{"Sample_Group": {"namespace": "gcf", "format": "{}"}}],
            "data": {"001": {"Sample_Group": "A"}, "S2": {"Sample_Group": "B"}},
        }
    }
    data, _, _ = render(tmp_path, folder, ["gcf_smallrna_cutadapt", *MODULE, "custom_content"], {"custom_data": sheet})
    stats = data["report_general_stats_data"]
    assert sorted(stats["gcf_smallrna"]) == sorted(stats["cutadapt"]) == ["001", "S2"]
    assert {sample for section in stats.values() for sample in section} == {"001", "S2"}


def invalid_case(case):
    """The two UNITAS logs, one of them broken as `case` says, and the message it must give."""
    first, second = log("unitas", "001"), log("unitas", "S2")
    if case == "tag":  # found by file name, so a broken tag cannot drop the sample from the report
        first["tag"] = "something else"
        message = "not tagged"
    elif case == "version":
        first["version"] = 2
        message = "unknown report log version 2"
    elif case == "version true":  # JSON true equals 1 in Python
        first["version"] = True
        message = "unknown report log version True"
    elif case == "route name":
        first["route"] = second["route"] = "Unitas"
        message = "unknown route 'Unitas'"
    elif case == "length twice":
        mirna = first["lengths"]["miRNA"]
        mirna["022"] = mirna.pop("22")
        message = "'022' is not a positive read length"
    elif case == "missing field":
        del first["mirna_top10_reads"]
        message = "no 'mirna_top10_reads'"
    elif case == "negative count":
        first["classes"][1][1] = -1
        message = "expected a finite nonnegative number, got -1"
    elif case == "text count":
        first["classes"][1][1] = "12"
        message = "expected a finite nonnegative number, got '12'"
    elif case == "class twice":
        first["classes"].append(["miRNA", 0])
        message = "'miRNA' is listed twice"
    elif case == "read accounting":
        first["filtered_reads"] += 5
        message = "the classes add up to 170000.0, the filtered reads are 170005.0"
    elif case == "duplicate sample":
        second["sample"] = "001"
        message = "Duplicate small-RNA sample '001'"
    elif case == "routes":
        second["route"] = "biocore"
        message = "has route 'biocore'"
    elif case == "class order":
        second["classes"][1], second["classes"][2] = second["classes"][2], second["classes"][1]
        message = "different classes or class order"
    elif case == "families":
        first["misc_rna_families"][3][0] = "snRNA"
        message = "misc_rna_families must be Y_RNA, 7SK, 7SL, other in that order"
    elif case == "family sum":
        first["misc_rna_families"][0][1] += 1
        message = "misc_rna_families add up to"
    elif case == "miRNA table":
        first["mirna_table_reads"] = 120001
        message = "mirna_table_reads 120001.0 is more than the miRNA class"
    elif case == "top 10":
        first["mirna_top10_reads"] = first["mirna_table_reads"] + 1
        message = "mirna_top10_reads 110001.0 is more than mirna_table_reads"
    elif case == "detection":
        first["mirna_detected"] = {"3": 10, "10": 11}
        message = "more miRNAs with at least 10 reads than with at least 3"
    elif case == "detection thresholds":
        first["mirna_detected"] = {"3": 10}
        message = "'mirna_detected' must give the miRNAs with at least 3 and 10 reads"
    elif case == "spike-in counter":
        del first["spikein_counted_by"]
        message = "a 'spike-in' class needs 'spikein_counted_by'"
    elif case == "length sum":
        first["lengths"]["miRNA"]["22"] += 1
        message = "lengths of 'miRNA' add up to"
    elif case == "lengths for one sample":
        del second["lengths"], second["misc_rna_family_lengths"]
        message = "read lengths must be given for every sample or none"
    elif case == "no family lengths":
        del first["misc_rna_family_lengths"]
        message = "no 'misc_rna_family_lengths' (required with 'lengths')"
    elif case == "family lengths without lengths":
        del first["lengths"]
        message = "'misc_rna_family_lengths' without 'lengths'"
    elif case == "family length sum":
        first["misc_rna_family_lengths"]["Y_RNA"]["30"] += 1
        message = "misc_rna_family_lengths of 'Y_RNA' add up to"
    elif case == "family lengths at one length":
        y_rna = first["misc_rna_family_lengths"]["Y_RNA"]
        y_rna["30"], y_rna["31"] = y_rna["30"] + 5, y_rna["31"] - 5  # the family's total stays
        message = "at 30 nt the misc ncRNA families have"
    elif case == "length class":
        del first["lengths"]["low_complexity"]
        message = "'lengths' must have exactly the log's classes"
    else:
        raise AssertionError(case)
    return first, second, message


CASES = [
    "tag",
    "version",
    "version true",
    "route name",
    "length twice",
    "missing field",
    "negative count",
    "text count",
    "class twice",
    "read accounting",
    "duplicate sample",
    "routes",
    "class order",
    "families",
    "family sum",
    "miRNA table",
    "top 10",
    "detection",
    "detection thresholds",
    "spike-in counter",
    "length sum",
    "lengths for one sample",
    "length class",
    "no family lengths",
    "family lengths without lengths",
    "family length sum",
    "family lengths at one length",
]


@pytest.mark.parametrize("case", CASES)
def test_invalid_logs_fail_a_non_strict_run(tmp_path, case):
    """Without --strict MultiQC would drop the module and exit 0; the after_modules hook stops the run."""
    first, second, message = invalid_case(case)
    folder = tmp_path / "inputs"
    write(folder / "a", first)
    write(folder / "b", second, f"{second['sample']}_b.smallrna.json")
    (folder / "a" / "001.cutadapt.json").write_text(json.dumps(merged_report()))
    returncode, output, report = run_like_the_workflow(tmp_path, folder, ["gcf_smallrna_cutadapt", *MODULE])
    assert returncode == 1, output
    output = " ".join(output.split())  # MultiQC wraps long messages
    assert "gcf_smallrna: invalid input:" in output and message in output, output
    assert not (report / "multiqc_report.html").exists()


def test_not_a_number_fails(tmp_path):
    """JSON from Python may carry NaN; it is not a count."""
    payload = json.dumps(log("unitas", "001")).replace("120000", "NaN", 1)
    folder = tmp_path / "inputs"
    folder.mkdir()
    (folder / "001.smallrna.json").write_text(payload)
    (folder / "001.cutadapt.json").write_text(json.dumps(merged_report()))
    returncode, output, _ = run_like_the_workflow(tmp_path, folder, ["gcf_smallrna_cutadapt", *MODULE])
    assert returncode == 1, output
    assert "gcf_smallrna: invalid input:" in output and "got nan" in output, output


def test_valid_logs_succeed_in_a_non_strict_run(tmp_path):
    returncode, output, report = run_like_the_workflow(tmp_path, inputs(tmp_path, "biocore"), MODULE)
    assert returncode == 0, output
    assert (report / "multiqc_report.html").exists()


def test_classes_with_no_reads(tmp_path):
    """Exports always carry the route's fixed rows, which can be 0: such classes get no length line, the other tabs
    keep their labels, and a sample without reads has no percentages."""
    zero = ("tRNA|mitochondrial", "low_complexity")
    first, second = log("unitas", "001"), log("unitas", "S2")
    for payload in (first, second):
        payload["classes"] = [[c, 0 if c in zero else n] for c, n in payload["classes"] if c != "misc ncRNA|nuclear"]
        payload["filtered_reads"] = sum(n for _, n in payload["classes"])
        payload["misc_rna_families"] = [[family, 0] for family, _ in payload["misc_rna_families"]]
        payload["lengths"] = {c: ({} if c in zero else payload["lengths"][c]) for c, _ in payload["classes"]}
        payload["misc_rna_family_lengths"] = {family: {} for family in smallrna.FAMILIES}
    second["classes"] = [[c, 0] for c, _ in second["classes"]]
    second["lengths"] = {c: {} for c, _ in second["classes"]}
    second.update(filtered_reads=0, mirna_table_reads=0, mirna_top10_reads=0, mirna_detected={"3": 0, "10": 0})
    write(tmp_path / "inputs" / "a", first)
    write(tmp_path / "inputs" / "b", second)
    data, html, _ = render(tmp_path, tmp_path / "inputs", MODULE)
    assert "shown by family" not in html  # no misc ncRNA class
    overview = data["report_plot_data"]["gcf_smallrna_lengths_plot"]["datasets"][0]
    assert sum(sum(cat["data"]) for cat in overview["cats"]) == pytest.approx(100)  # averaged over 001 only
    plot = data["report_plot_data"]["gcf_smallrna_class_lengths_plot"]
    assert [dataset["label"] for dataset in plot["datasets"]] == [
        "miRNA",
        "tRNA (nuclear)",
        "rRNA (nuclear)",
        "rRNA (mitochondrial)",
        OTHER,  # tRNA (mitochondrial) and low_complexity with no reads, spike-in and piRNA cluster
        "no annotation (unannotated)",
    ]
    stats = data["report_general_stats_data"]["gcf_smallrna"]
    assert "percent_mirna" not in stats["S2"] and "percent_top10" not in stats["S2"]
    assert stats["S2"]["mirna_detected_10"] == 0
    assert "gcf_smallrna_misc_rna_families_plot" not in data["report_plot_data"]
    assert "gcf_smallrna_classes_plot" in data["report_plot_data"]


def test_the_tag_can_be_anywhere(tmp_path):
    """A writer may order or indent the fields as it likes."""
    for sample in ("001", "S2"):
        payload = log("unitas", sample)
        payload["tag"] = payload.pop("tag")  # last key
        payload["contract"] = "unknown fields are ignored"
        folder = tmp_path / "inputs" / sample
        folder.mkdir(parents=True)
        (folder / f"{sample}.smallrna.json").write_text(json.dumps(payload, indent=4))
    data, _, _ = render(tmp_path, tmp_path / "inputs", MODULE)
    assert sorted(data["report_general_stats_data"]["gcf_smallrna"]) == ["001", "S2"]


def test_unexpected_errors_also_fail_a_non_strict_run(tmp_path):
    """A length like '²' passes str.isdigit(); it must be reported as invalid input, not drop the module silently."""
    first = log("unitas", "001")
    first["lengths"]["miRNA"]["²"] = first["lengths"]["miRNA"].pop("22")
    folder = tmp_path / "inputs"
    write(folder, first)
    (folder / "001.cutadapt.json").write_text(json.dumps(merged_report()))
    returncode, output, _ = run_like_the_workflow(tmp_path, folder, ["gcf_smallrna_cutadapt", *MODULE])
    assert returncode == 1, output
    assert "gcf_smallrna: invalid input:" in output and "not a positive read length" in output
