"""Small-RNA report data from the route's MuData object (gcf-workflows smallrna; gcfntnu/gcf-multiqc#13).

`gcf_smallrna` reads only the report logs that the gcf-workflows small-RNA workflow's `smallrna_mudata.py export`
writes from a quantification route's MuData object, UNITAS or biocore 2.0, in the same run as the delivered tables:
one JSON file per sample, `<sample>.smallrna.json`, tagged TAG. The report is therefore the same for both routes, and its
numbers are those of the delivered tables. The module never reads the delivered tables, the object or a route's own
files.

A log holds (version 1):
- `tag`, `version`, `route` (`unitas` or `biocore`), `sample` (the sample ID; the report name is cleaned as by other
  modules, so it lines up with the cutadapt reports, and `001` stays `001`);
- `filtered_reads`: the sample's reads after trimming and filtering, from the trim route's report rather than the object
  (with cutadapt, the merged report's `read_counts.output`), which the classes must add up to: the read-accounting
  check;
- `classes`: `[class_id, reads]` pairs in the object's order, every filtered read once (the `classes` modality,
  `class_counts.tsv`); a `class_id` is `<class>` or `<class>|<part>`, and the parts differ by route. A read on features
  of more than one class of one level is shared, so counts are read shares and can be fractional;
- `misc_rna_families`: `[family, reads]` for Y_RNA, 7SK, 7SL and other, in that order; they add up to the `misc ncRNA`
  classes (`misc_rna_families.tsv`);
- `mirna_table_reads`: the sample's total in the delivered miRNA table (`mir_counts.tsv`, the object's default miRNA
  layer), at most the `miRNA` class (every isomiR);
- `mirna_detected`: `{"3": n, "10": n}`, the miRNAs of that table with at least 3 and at least 10 reads;
- `mirna_top10_reads`: the sample's 10 largest counts in that table, added up;
- `spikein_counted_by`, when there is a `spike-in` class: `spike-in filter` (removed before quantification) or `route`
  (counted by the route among its annotations), as the object's `spikein.uns['counted_by']`;
- optionally `lengths`: `{class_id: {length: reads}}` for every class, adding up to its reads, and with it
  `misc_rna_family_lengths`: `{family: {length: reads}}` for the four families, each adding up to the family's reads;
  at every length they add up to the `misc ncRNA` classes.
Other fields, such as the object's `contract` version, are ignored. Logs are found by file name, and a file of that
name without the tag stops the run, so a broken log cannot drop out of the report.

Reports select the module explicitly (`-m gcf_smallrna`); default runs leave it out. Invalid input (a wrong tag or
version, a missing field, a count that is not a finite nonnegative number, a sample named twice, samples of different
routes or with different classes, sums that do not add up) stops the run with exit code 1 before a report is written,
also without `--strict` (`gcf_multiqc.input_errors`, as `gcf_smallrna_cutadapt`).

Colors are fixed per class, the same in every report and for both routes: related classes share a hue (a class's
compartments, the misc ncRNA families) and differ in lightness. They were checked for adjacent-segment separation
under protanopia and deuteranopia and with full color vision, for the class orders both routes write (see COLORS).
"""

import json
import math
import os

from multiqc import config
from multiqc.base_module import BaseMultiqcModule, ModuleNoSamplesFound
from multiqc.plots import bargraph, linegraph

from gcf_multiqc import input_errors

TAG = "GCF small-RNA report data, from the route's MuData object"
VERSIONS = {1}
MIRNA = "miRNA"
MISC = "misc ncRNA"
NO_ANNOTATION = "no annotation"
SPIKEIN = "spike-in"
FAMILIES = ("Y_RNA", "7SK", "7SL", "other")
FAMILY_NAMES = {"Y_RNA": "Y RNA", "7SK": "7SK RNA", "7SL": "7SL RNA (SRP RNA)", "other": "other misc ncRNA"}
FAMILY_KEY = "misc ncRNA family: "  # class-plot keys of the families, never a class_id
ROUTES = {"unitas": "UNITAS", "biocore": "biocore 2.0"}
COUNTED_BY = {
    "spike-in filter": "counted by the spike-in filter before quantification",
    "route": "counted by the route among its annotations",
}
DETECTION = ("3", "10")
LENGTH_MIN_READS = 100  # a class's length distribution is shown for samples with at least this many of its reads
MIN_PERCENT = 1.0  # a plot row with less than this % of the filtered reads in every sample is drawn in MINOR
MINOR = "minor classes"  # plot key of the rows drawn together (two or more), never a class_id
MINOR_LABEL = "other"  # the class map's `other` and the small rows; minor_note says which
OTHER = "other"  # the class map's catch-all class: always drawn in MINOR
ADDED = (SPIKEIN, "contaminant", NO_ANNOTATION, "low_complexity")  # the rows a route writes after the class map's
COMPARTMENTS = ("nuclear", "mitochondrial")
CLASS_NAMES = {
    "hairpin": "miRNA hairpin, not on an arm",
    "low_complexity": "low complexity",
}  # report names of classes whose own name is unclear
PART_NAMES = {"unusable": "aligned, not usable"}
PARTS_HELP = {
    "unitas": "In UNITAS, `no annotation` is *unannotated*, reads without a match, and *piRNA cluster*, reads whose only "
    "match is a piRNA cluster (a match, not a confirmed piRNA); older UNITAS results may also include reads marked as low "
    "complexity.",
    "biocore": "biocore 2.0 aligns the reads to the genome. Its `no annotation` is *no feature*, a usable alignment "
    "without an annotated feature; *aligned, not usable*, aligned, but none of the read's best alignments is usable (a "
    "usable alignment has no indels or clipping, and no mismatches or at most 2, all in the read's last 3 bases, as "
    "untemplated tails; a tRNA read may have one more, for a modified base); and *unaligned*, no alignment. *miRNA "
    "hairpin, not on an arm* are reads on an Ensembl miRNA gene but on no mature arm of the miRNA reference (the loop, "
    "reads off the arms, miRNA genes the reference lacks), counted apart from miRNA.",
}

# Fixed colors by class_id (families by FAMILY_KEY + family), then by class (`color`). Hues from a validated categorical
# palette; lightness steps of one hue for related classes. The classes are the class map's (gcf-workflows
# smallrna/rules/quant/rna_classes.tsv) in its compartments; a class that is neither gets OTHER_COLOR.
#
# Both routes write miRNA, the class map's classes by level, name and compartment (nuclear first), spike-in and
# contaminant, then the no annotation parts. In that order every adjacent pair is at least ΔE 8 apart (OKLab x 100)
# under protanopia and deuteranopia and 15 with full color vision, whichever optional rows (hairpin, the mitochondrial
# rows, other, spike-in, contaminant) a project has and with the families folded in or not, as long as tRNA, rRNA,
# misc ncRNA, snRNA, snoRNA, mRNA, lncRNA and pseudogene all have reads. Without one of those, a pair can fall below:
# no lncRNA puts pseudogene next to mRNA (mitochondrial), no pseudogene puts lncRNA next to other. The other row (MINOR,
# and the class map's own `other`) and the no annotation greys pass against every row that can border them, and are
# apart in the legend, but for two pairs that need a part of no annotation under MIN_PERCENT: piRNA cluster next to
# low_complexity (ΔE 7.7 under protanopia) and no feature next to unaligned (13.8 with full color vision).
COLORS = {
    "miRNA": "#2880e3",
    "hairpin|nuclear": "#7fb7ff",
    "tRNA|nuclear": "#2ca033",
    "tRNA|mitochondrial": "#015b0c",
    "rRNA|nuclear": "#e375a2",
    "rRNA|mitochondrial": "#9f3866",
    "misc ncRNA|nuclear": "#976706",
    "misc ncRNA|mitochondrial": "#d99509",
    FAMILY_KEY + "Y_RNA": "#976706",
    FAMILY_KEY + "7SK": "#d99509",
    FAMILY_KEY + "7SL": "#6f4a01",
    FAMILY_KEY + "other": "#23c39e",
    "snRNA|nuclear": "#015e4b",
    "snoRNA|nuclear": "#078f73",
    "mRNA|nuclear": "#8068fe",
    "mRNA|mitochondrial": "#542dc4",
    "lncRNA|nuclear": "#b1acfe",
    "pseudogene|nuclear": "#6546dc",
    "other|nuclear": "#dbcec4",
    MINOR: "#dbcec4",
    "spike-in": "#e3631b",
    "contaminant": "#bb041f",
    "no annotation|piRNA cluster": "#5d5d5d",
    "no annotation|unannotated": "#929292",
    "no annotation|no feature": "#5d5d5d",
    "no annotation|unusable": "#929292",
    "no annotation|unaligned": "#383838",
    "low_complexity": "#ec4647",
}
CLASS_COLORS = {  # a class in a part COLORS does not list: its first listed part's color
    class_id.partition("|")[0]: value for class_id, value in reversed(COLORS.items()) if "|" in class_id
}
OTHER_COLOR = "#dbcec4"


def invalid(message):
    return input_errors.invalid("gcf_smallrna", message)


def label(class_id, split=frozenset()):
    """The report name of a plot row: `no annotation|unaligned` as `no annotation (unaligned)`; `tRNA|nuclear` as
    `tRNA (nuclear)` when tRNA is in `split` (the report has it in both compartments), otherwise as `tRNA`; a family by
    its name. CLASS_NAMES and PART_NAMES rename unclear classes and parts."""
    if class_id == MINOR:
        return MINOR_LABEL
    if class_id.startswith(FAMILY_KEY):
        return FAMILY_NAMES[class_id[len(FAMILY_KEY) :]]
    name, _, part = class_id.partition("|")
    shown = CLASS_NAMES.get(name, name)
    if part in COMPARTMENTS and name not in split:
        return shown
    return f"{shown} ({PART_NAMES.get(part, part)})" if part else shown


def split_classes(class_ids):
    """The classes with rows in more than one compartment: their labels name the compartment."""
    compartments = {}
    for class_id in class_ids:
        name, _, part = class_id.partition("|")
        if part in COMPARTMENTS:
            compartments.setdefault(name, set()).add(part)
    return frozenset(name for name, parts in compartments.items() if len(parts) > 1)


def color(key):
    return COLORS.get(key) or CLASS_COLORS.get(key.partition("|")[0], OTHER_COLOR)


def close(a, b):
    return math.isclose(a, b, rel_tol=1e-6, abs_tol=1e-6)


def count(value, where):
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or value < 0:
        raise invalid(f"{where}: expected a finite nonnegative number, got {value!r}")
    return float(value)


def integer(value, where):
    if isinstance(value, bool) or not isinstance(value, int) or value < 0:
        raise invalid(f"{where}: expected a nonnegative integer, got {value!r}")
    return value


def pairs(value, where):
    """`[[name, reads], …]` as ordered `(name, reads)` pairs; names must be distinct, nonempty strings."""
    if not isinstance(value, list) or not value:
        raise invalid(f"{where}: expected a nonempty list of [name, reads] pairs")
    result = []
    for item in value:
        if not isinstance(item, list) or len(item) != 2 or not isinstance(item[0], str) or not item[0]:
            raise invalid(f"{where}: expected [name, reads] pairs, got {item!r}")
        if item[0] in dict(result):
            raise invalid(f"{where}: {item[0]!r} is listed twice")
        result.append((item[0], count(item[1], f"{where} {item[0]!r}")))
    return result


def class_name(class_id):
    return class_id.partition("|")[0]


def parse_log(data, source):
    """One sample's report log, checked; raises (and records) on invalid input."""
    if not isinstance(data, dict) or data.get("tag") != TAG:
        raise invalid(f"{source}: not tagged {TAG!r}")
    if type(data.get("version")) is not int or data["version"] not in VERSIONS:  # JSON true is not 1
        raise invalid(f"{source}: unknown report log version {data.get('version')!r}")
    required = ("route", "sample", "filtered_reads", "classes", "misc_rna_families", "mirna_table_reads")
    for field in (*required, "mirna_detected", "mirna_top10_reads"):
        if field not in data:
            raise invalid(f"{source}: no {field!r}")
    for field in ("route", "sample"):
        if not isinstance(data[field], str) or not data[field]:
            raise invalid(f"{source}: {field!r} must be a nonempty string")
    if data["route"] not in ROUTES:
        raise invalid(f"{source}: unknown route {data['route']!r}; expected one of {', '.join(ROUTES)}")
    filtered = count(data["filtered_reads"], f"{source} filtered_reads")
    classes = pairs(data["classes"], f"{source} classes")
    reads = dict(classes)
    if MIRNA not in reads:
        raise invalid(f"{source}: no {MIRNA!r} class")
    if not close(sum(reads.values()), filtered):
        raise invalid(f"{source}: the classes add up to {sum(reads.values())}, the filtered reads are {filtered}")
    families = pairs(data["misc_rna_families"], f"{source} misc_rna_families")
    if tuple(name for name, _ in families) != FAMILIES:
        raise invalid(f"{source}: misc_rna_families must be {', '.join(FAMILIES)} in that order")
    misc = sum(n for class_id, n in classes if class_name(class_id) == MISC)
    if not close(sum(n for _, n in families), misc):
        raise invalid(
            f"{source}: misc_rna_families add up to {sum(n for _, n in families)}, the {MISC} classes to {misc}"
        )
    table = count(data["mirna_table_reads"], f"{source} mirna_table_reads")
    if table > reads[MIRNA] and not close(table, reads[MIRNA]):
        raise invalid(f"{source}: mirna_table_reads {table} is more than the {MIRNA} class, {reads[MIRNA]}")
    top10 = count(data["mirna_top10_reads"], f"{source} mirna_top10_reads")
    if top10 > table and not close(top10, table):
        raise invalid(f"{source}: mirna_top10_reads {top10} is more than mirna_table_reads {table}")
    detected = data["mirna_detected"]
    if not isinstance(detected, dict) or set(detected) != set(DETECTION):
        raise invalid(f"{source}: 'mirna_detected' must give the miRNAs with at least {' and '.join(DETECTION)} reads")
    detected = {k: integer(detected[k], f"{source} mirna_detected {k}") for k in DETECTION}
    if detected["10"] > detected["3"]:
        raise invalid(f"{source}: more miRNAs with at least 10 reads than with at least 3")
    counted_by = data.get("spikein_counted_by")
    if SPIKEIN in reads and counted_by not in COUNTED_BY:
        raise invalid(f"{source}: a {SPIKEIN!r} class needs 'spikein_counted_by', one of {', '.join(COUNTED_BY)}")
    lengths = family_lengths = None
    if data.get("lengths") is not None:
        lengths = parse_lengths(data["lengths"], classes, source, "lengths")
        if data.get("misc_rna_family_lengths") is None:
            raise invalid(f"{source}: no 'misc_rna_family_lengths' (required with 'lengths')")
        family_lengths = parse_lengths(data["misc_rna_family_lengths"], families, source, "misc_rna_family_lengths")
        misc = [class_id for class_id, _ in classes if class_name(class_id) == MISC]
        for length in sorted({n for h in (*lengths.values(), *family_lengths.values()) for n in h}):
            in_families = sum(h.get(length, 0.0) for h in family_lengths.values())
            in_classes = sum(lengths[c].get(length, 0.0) for c in misc)
            if not close(in_families, in_classes):
                raise invalid(
                    f"{source}: at {length} nt the misc ncRNA families have {in_families} reads, the {MISC} classes "
                    f"{in_classes}"
                )
    elif data.get("misc_rna_family_lengths") is not None:
        raise invalid(f"{source}: 'misc_rna_family_lengths' without 'lengths'")
    return {
        "route": data["route"],
        "sample": data["sample"],
        "filtered_reads": filtered,
        "classes": classes,
        "families": families,
        "mirna_table_reads": table,
        "mirna_detected": detected,
        "mirna_top10_reads": top10,
        "spikein_counted_by": counted_by if SPIKEIN in reads else None,
        "lengths": lengths,
        "family_lengths": family_lengths,
    }


def parse_lengths(value, classes, source, field):
    """`{name: {length: reads}}` for exactly the names of `classes` (`[(name, reads), ...]`: the log's classes or misc
    ncRNA families), each adding up to the name's reads."""
    if not isinstance(value, dict) or set(value) != {class_id for class_id, _ in classes}:
        kind = "classes" if field == "lengths" else "misc ncRNA families"
        raise invalid(f"{source}: {field!r} must have exactly the log's {kind}")
    result = {}
    for class_id, reads in classes:
        histogram = value[class_id]
        if not isinstance(histogram, dict):
            raise invalid(f"{source}: lengths of {class_id!r} must be an object of length: reads")
        result[class_id] = {}
        for length, n in histogram.items():
            if not (length.isascii() and length.isdigit()) or int(length) < 1 or length != str(int(length)):
                raise invalid(f"{source}: lengths of {class_id!r}: {length!r} is not a positive read length")
            result[class_id][int(length)] = count(n, f"{source} lengths of {class_id!r} at {length}")
        total = sum(result[class_id].values())
        if not close(total, reads):
            raise invalid(f"{source}: {field} of {class_id!r} add up to {total}, its reads to {reads}")
    return result


def check_samples(logs):
    """The samples of one report: one route, the same classes in the same order, lengths for all or none."""
    first_source, first = next(iter(logs.items()))
    for source, log in logs.items():
        for field in ("route", "spikein_counted_by"):
            if log[field] != first[field]:
                raise invalid(f"{source} has {field} {log[field]!r}, {first_source} {first[field]!r}")
        if [c for c, _ in log["classes"]] != [c for c, _ in first["classes"]]:
            raise invalid(f"{source} and {first_source} have different classes or class order")
        if (log["lengths"] is None) != (first["lengths"] is None):
            raise invalid(f"{source} and {first_source}: read lengths must be given for every sample or none")


def class_rows(log):
    """The class plot's rows: the log's classes, with a single misc ncRNA class replaced by its families (they add up
    to it), so Y RNA, 7SK and 7SL are shown as shares of all filtered reads."""
    misc = [class_id for class_id, _ in log["classes"] if class_name(class_id) == MISC]
    rows = []
    for class_id, reads in log["classes"]:
        if len(misc) == 1 and class_id == misc[0]:
            rows += [(FAMILY_KEY + family, n) for family, n in log["families"]]
        else:
            rows.append((class_id, reads))
    return rows, len(misc) == 1


def percent(part, whole):
    return 100.0 * part / whole if whole > 0 else None


def group_minor(rows, filtered):
    """Plot rows with the small ones drawn together. `rows` is {sample: [(key, reads), ...]}, every sample with the
    same keys in the same order, and `filtered` {sample: filtered reads}. A row is minor when it has less than
    MIN_PERCENT of the filtered reads in every sample, or is the class map's `other`; miRNA never is. Two or more minor
    rows become one row, MINOR, placed after the class map's classes (before spike-in, contaminant and no annotation);
    a single one stays itself. Returns ({sample: {key: reads}} in the plot's order, the minor keys)."""
    order = [key for key, _ in next(iter(rows.values()))]
    values = {sample: dict(pairs) for sample, pairs in rows.items()}

    def small(key):
        return all((percent(values[sample][key], filtered[sample]) or 0.0) < MIN_PERCENT for sample in values)

    minor = [key for key in order if key != MIRNA and (class_name(key) == OTHER or small(key))]
    if len(minor) < 2:
        return values, []
    at = next((i for i, key in enumerate(order) if class_name(key) in ADDED), len(order))
    keys = [k for k in order[:at] if k not in minor] + [MINOR] + [k for k in order[at:] if k not in minor]
    grouped = {
        sample: {k: sum(row[m] for m in minor) if k == MINOR else row[k] for k in keys}
        for sample, row in values.items()
    }
    return grouped, minor


def minor_note(minor, split):
    if not minor:
        return ""
    return (
        f" *{MINOR_LABEL}* groups the following rows, including classes below {MIN_PERCENT:g}% of filtered reads in every sample: "
        + ", ".join(label(key, split) for key in minor)
        + "."
    )


class MultiqcModule(BaseMultiqcModule):
    def __init__(self):
        super().__init__(
            name="Small RNA",
            anchor="gcf_smallrna",
            href="https://github.com/gcfntnu/gcf-workflows",
            info="RNA classes, read lengths and miRNA statistics of the delivered quantification route, from its "
            "MuData object.",
        )
        try:
            self.gcf_build()
        except (ModuleNoSamplesFound, input_errors.InputError):
            raise
        except Exception as error:
            # Anything else is invalid input too: record it, so a non-strict run does not drop the module silently.
            raise invalid(f"{type(error).__name__}: {error}") from error

    def gcf_build(self):
        logs = {}
        sources = {}
        for f in self.find_log_files("gcf_smallrna"):
            source = os.path.join(f["root"], f["fn"])
            try:
                data = json.loads(f["f"])
            except ValueError:
                raise invalid(f"Not valid JSON: {source}") from None
            log = parse_log(data, source)
            sample = self.clean_s_name(log["sample"], f)
            if sample in sources:
                raise invalid(f"Duplicate small-RNA sample {sample!r}: {sources[sample]} and {source}")
            sources[sample] = source
            logs[source] = log
            log["name"] = sample
            self.add_data_source(f, sample)
        if not logs:
            raise ModuleNoSamplesFound
        check_samples(logs)
        logs = {log["name"]: log for log in logs.values()}
        kept = self.ignore_samples(logs)
        if not kept:
            raise ModuleNoSamplesFound
        logs = {name: logs[name] for name in logs if name in kept}
        self.add_software_version(config.version, software_name="MultiQC")
        first = next(iter(logs.values()))
        self.gcf_route = ROUTES.get(first["route"], first["route"])
        config.report_header_info = [*(config.report_header_info or []), {"Small RNA quantifier": self.gcf_route}]
        self.gcf_route_id = first["route"]
        self.gcf_split = split_classes(class_id for class_id, _ in first["classes"])
        self.write_data_file({name: dict(log["classes"]) for name, log in logs.items()}, "multiqc_gcf_smallrna_classes")
        self.write_data_file(
            {name: dict(log["families"]) for name, log in logs.items()}, "multiqc_gcf_smallrna_misc_rna_families"
        )
        self.gcf_general_stats(logs)
        folded = self.gcf_classes(logs)
        if first["lengths"] is not None:
            self.gcf_lengths(logs)
        if not folded:
            self.gcf_families(logs)

    def gcf_general_stats(self, logs):
        first = next(iter(logs.values()))
        data = {}
        for name, log in logs.items():
            reads = dict(log["classes"])
            filtered = log["filtered_reads"]
            values = {
                "mirna_reads": reads[MIRNA],
                "percent_mirna": percent(reads[MIRNA], filtered),
                "percent_no_annotation": percent(
                    sum(n for c, n in log["classes"] if class_name(c) == NO_ANNOTATION), filtered
                ),
                "mirna_detected_10": log["mirna_detected"]["10"],
                "mirna_detected_3": log["mirna_detected"]["3"],
                "percent_top10": percent(log["mirna_top10_reads"], log["mirna_table_reads"]),
            }
            if log["spikein_counted_by"]:
                values["spikein_reads"] = reads[SPIKEIN]
                values["percent_spikein"] = percent(reads[SPIKEIN], filtered)
            data[name] = {key: value for key, value in values.items() if value is not None}
        self.write_data_file(data, "multiqc_gcf_smallrna")
        parts = {
            "unitas": "UNITAS: reads without a match or only in a piRNA cluster",
            "biocore": "biocore 2.0: reads without an alignment, a usable alignment or a feature",
        }
        headers = {
            "mirna_reads": {
                "title": "miRNA reads",
                "description": "Reads of the miRNA class (every isomiR)",
                "shared_key": "read_count",
                "min": 0,
                "scale": "Blues",
            },
            "percent_mirna": {
                "title": "% miRNA",
                "description": "miRNA reads (every isomiR) as a share of the filtered reads",
                "min": 0,
                "max": 100,
                "suffix": "%",
                "scale": "YlGn",
            },
            "percent_no_annotation": {
                "title": "% no annotation",
                "description": "Filtered reads in the no annotation class; "
                + parts.get(first["route"], "its parts are the route's own"),
                "min": 0,
                "max": 100,
                "suffix": "%",
                "scale": "OrRd",
            },
            "mirna_detected_10": {
                "title": "# miRNAs",
                "description": "miRNAs with at least 10 reads in the delivered miRNA table (mir_counts.tsv, the default "
                "layer); depends on sequencing depth",
                "min": 0,
                "scale": "Blues",
                "format": "{:,.0f}",
            },
            "mirna_detected_3": {
                "title": "# miRNAs ≥ 3",
                "description": "miRNAs with at least 3 reads in the delivered miRNA table (mir_counts.tsv)",
                "min": 0,
                "scale": "Blues",
                "format": "{:,.0f}",
                "hidden": True,
            },
            "percent_top10": {
                "title": "% top 10 miRNAs",
                "description": "Share of the delivered miRNA table's reads (mir_counts.tsv) in the sample's 10 most "
                "abundant miRNAs: how concentrated the miRNA reads are",
                "min": 0,
                "max": 100,
                "suffix": "%",
                "scale": "Purples",
            },
        }
        if first["spikein_counted_by"]:
            how = COUNTED_BY[first["spikein_counted_by"]]
            headers["spikein_reads"] = {
                "title": "Spike-in reads",
                "description": f"Reads on the spike-in sequences, {how}",
                "min": 0,
                "scale": "Oranges",
                "format": "{:,.0f}",
            }
            headers["percent_spikein"] = {
                "title": "% spike-in",
                "description": f"Spike-in reads as a share of the filtered reads, {how}",
                "min": 0,
                "max": 100,
                "suffix": "%",
                "scale": "Oranges",
            }
        self.general_stats_addcols(data, headers)

    def gcf_classes(self, logs):
        """The RNA class plot; returns whether the misc ncRNA families could be shown in it."""
        rows = {name: class_rows(log) for name, log in logs.items()}
        folded = all(fold for _, fold in rows.values())
        rows, minor = group_minor(
            {name: r for name, (r, _) in rows.items()}, {name: log["filtered_reads"] for name, log in logs.items()}
        )
        order = list(next(iter(rows.values())))
        family = (
            " The misc ncRNA class is shown by family (Y RNA, 7SK, 7SL, other), as shares of all filtered reads."
            if folded
            else ""
        )
        family += minor_note(minor, self.gcf_split)
        self.add_section(
            name="RNA classes",
            anchor="gcf_smallrna_classes",
            description=f"Filtered reads by RNA class, as the delivered `class_counts.tsv` ({self.gcf_route} route).{family}",
            helptext="Every filtered read is counted once. The route assigns it by the class map the routes share; a "
            "read on features of more than one class of the same level is shared between them, so counts are read "
            "shares and can be fractional. Classes are in the route's order; a compartment (nuclear, mitochondrial) is "
            "named when the class has rows in both.\n\n"
            + PARTS_HELP.get(self.gcf_route_id, "")
            + " The `no annotation` parts are each route's own and not equivalent between the routes.\n\n"
            "The composition is that of the sequenced reads, not of the RNA in the sample: ligation, modifications and "
            "library preparation favour some classes.",
            plot=bargraph.plot(
                rows,
                {key: {"name": label(key, self.gcf_split), "color": color(key)} for key in order},
                {
                    "id": "gcf_smallrna_classes_plot",
                    "title": "Small RNA: RNA classes",
                    "ylab": "Filtered reads",
                    "cpswitch_c_active": False,
                    "cpswitch_counts_label": "Reads",
                    "cpswitch_percent_label": "% of filtered reads",
                },
            ),
        )
        return folded

    def gcf_lengths(self, logs):
        classes = [class_id for class_id, _ in next(iter(logs.values()))["classes"]]
        lengths = sorted({length for log in logs.values() for h in log["lengths"].values() for length in h})
        if not lengths:
            return  # no reads at all
        self.write_data_file(
            {f"{name} {c}": log["lengths"][c] for name, log in logs.items() for c in classes},
            "multiqc_gcf_smallrna_lengths",
        )
        self.write_data_file(
            {f"{name} {f}": log["family_lengths"][f] for name, log in logs.items() for f in FAMILIES},
            "multiqc_gcf_smallrna_misc_rna_family_lengths",
        )
        # The class plot's rows: a single misc ncRNA class by family, small rows together.
        rows = {name: class_rows(log) for name, log in logs.items()}
        folded = all(fold for _, fold in rows.values())
        reads, minor = group_minor(
            {name: r for name, (r, _) in rows.items()}, {name: log["filtered_reads"] for name, log in logs.items()}
        )
        order = list(next(iter(reads.values())))
        histograms = {}
        for name, log in logs.items():
            own = dict(log["lengths"])
            own.update({FAMILY_KEY + f: h for f, h in log["family_lengths"].items()})
            histograms[name] = {key: own[key] for key in order if key != MINOR}
            if minor:
                histograms[name][MINOR] = {}
                for key in minor:
                    for length, n in own[key].items():
                        histograms[name][MINOR][length] = histograms[name][MINOR].get(length, 0.0) + n
        family = " The misc ncRNA class is shown by family, as in the RNA classes plot." if folded else ""
        # Every class at every length, as % of the sample's filtered reads, averaged over the samples (each sample
        # weighs the same). A length a class does not list has no reads of it: its lengths add up to its reads.
        mean = {}
        for length in range(lengths[0], lengths[-1] + 1):
            row = {}
            for c in order:
                shares = [
                    percent(histograms[name][c].get(length, 0.0), log["filtered_reads"])
                    for name, log in logs.items()
                    if log["filtered_reads"] > 0  # a sample without reads has no shares
                ]
                row[c] = sum(shares) / len(shares)
            mean[f"{length} nt"] = row
        self.add_section(
            name="Read lengths by RNA class",
            anchor="gcf_smallrna_lengths",
            description="Which RNA classes make up the reads of each length: % of the filtered reads, averaged over the "
            "samples with reads (each sample weighs the same). The percentage view gives each length's class composition."
            + family,
            helptext="Peaks often have a class behind them: miRNA at 21–23 nt, tRNA fragments and halves, Y RNA "
            "fragments, broad rRNA fragments. Unassigned reads in the miRNA length range can point to an annotation "
            "problem, though length alone cannot show it. The per-class distributions below show the samples apart.",
            plot=bargraph.plot(
                mean,
                {c: {"name": label(c, self.gcf_split), "color": color(c)} for c in order},
                {
                    "id": "gcf_smallrna_lengths_plot",
                    "title": "Small RNA: read lengths by RNA class",
                    "ylab": "% of filtered reads (mean of the samples)",
                    "sort_samples": False,
                    "cpswitch_counts_label": "% of filtered reads",
                    "cpswitch_percent_label": "Class composition at each length",
                    "tt_decimals": 2,
                },
            ),
        )
        # Each class's own distribution per sample, as % of the sample's reads of that class, at every length of the
        # report's range (so every tab has the same x axis); samples with fewer than LENGTH_MIN_READS reads of the
        # class are left out of that class.
        datasets, labels = [], []
        for c in order:
            shown = {
                name: histograms[name][c] for name in logs if reads[name][c] >= LENGTH_MIN_READS and histograms[name][c]
            }
            if not shown:
                continue
            datasets.append(
                {
                    name: {
                        length: 100.0 * h.get(length, 0.0) / sum(h.values())
                        for length in range(lengths[0], lengths[-1] + 1)
                    }
                    for name, h in shown.items()
                }
            )
            name = label(c, self.gcf_split)
            reads_of = "reads in these classes" if c == MINOR else f"{name} reads"
            labels.append({"name": name, "ylab": f"% of the sample's {reads_of}"})
        if datasets:
            self.add_section(
                name="Read lengths within each RNA class",
                anchor="gcf_smallrna_class_lengths",
                description="Each sample's read lengths within one RNA class, as % of its reads of that class, so the "
                "shapes compare across samples whatever the depth. Every tab spans the same lengths. How many reads a "
                f"class has is in the RNA classes plot; samples with fewer than {LENGTH_MIN_READS} reads of a class are left "
                "out of it.",
                plot=linegraph.plot(
                    datasets,
                    {
                        "id": "gcf_smallrna_class_lengths_plot",
                        "title": "Small RNA: read lengths within each RNA class",
                        "xlab": "Read length (nt)",
                        "ylab": "% of the class's reads",
                        "ymin": 0,
                        "x_decimals": 0,
                        "tt_decimals": 1,
                        "data_labels": labels,
                    },
                ),
            )

    def gcf_families(self, logs):
        """Only when the misc ncRNA families cannot be shown in the class plot (more than one misc ncRNA class)."""
        families = {name: dict(log["families"]) for name, log in logs.items()}
        if not any(any(row.values()) for row in families.values()):
            return
        self.add_section(
            name="misc ncRNA families",
            anchor="gcf_smallrna_misc_rna_families",
            description=f"Reads of the {MISC} classes by family, as the delivered `misc_rna_families.tsv`.",
            plot=bargraph.plot(
                families,
                {f: {"name": FAMILY_NAMES[f], "color": color(FAMILY_KEY + f)} for f in FAMILIES},
                {
                    "id": "gcf_smallrna_misc_rna_families_plot",
                    "title": "Small RNA: misc ncRNA families",
                    "ylab": "Reads",
                    "cpswitch_counts_label": "Reads",
                    "cpswitch_percent_label": f"% of {MISC} reads",
                },
            ),
        )
