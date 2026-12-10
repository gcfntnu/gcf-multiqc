"""GCF's FastQC selector, implemented by the upstream FastQC parser."""

from copy import deepcopy

from multiqc import config
from multiqc.modules.fastqc.fastqc import MultiqcModule as NativeFastQC
from multiqc.types import Anchor


class MultiqcModule(NativeFastQC):
    """Keep FastQC plots and the legacy selector without duplicate summary columns.

    The plugin registers ``fastqc_rnaseq/*`` search patterns before file search.
    The native parser remains responsible for FastQC data, assets and plots.
    """

    def __init__(self):
        self.mod_cust_config = {
            **self.mod_cust_config,
            "generalstats": False,
        }
        super().__init__()

    def _clean_s_name(self, *args, fn_clean_exts=None, **kwargs):
        # The compatibility hook also installs mate cleaning for summary modules.
        # FastQC keeps both mates unless the workflow explicitly declares single-end reads.
        rules = config.fn_clean_exts if fn_clean_exts is None else fn_clean_exts
        local_rules = deepcopy([rule for rule in rules if rule not in ("_R1", "_R2")])
        if getattr(config, "gcf_fastqc_single_end", False):
            local_rules.append({"type": "regex", "pattern": "_R1$"})
        return super()._clean_s_name(*args, fn_clean_exts=local_rules, **kwargs)

    def find_log_files(self, sp_key, *args, **kwargs):
        # This is called immediately after native module initialization, before
        # parsing or plotting. Set our identity without inventing a custom
        # anchor, which would also rename the exported multiqc_fastqc file.
        self.anchor = Anchor(self.mod_cust_config.get("anchor", "fastqc_rnaseq"))
        self.intro = self._get_intro()
        if sp_key.startswith("fastqc/"):
            sp_key = "fastqc_rnaseq/" + sp_key.removeprefix("fastqc/")
        return super().find_log_files(sp_key, *args, **kwargs)

    def fastqc_general_stats(self):
        # Native FastQC may choose the Falco anchor from its input. The GCF
        # selector keeps a stable anchor for existing section-order settings.
        self.anchor = Anchor(self.mod_cust_config.get("anchor", "fastqc_rnaseq"))
        self.intro = self._get_intro()

    def add_section(self, *args, **kwargs):
        # User-supplied custom anchors are prepended by BaseMultiqcModule.
        # Otherwise use the stable GCF section IDs directly.
        prefix = "" if self.mod_cust_config.get("anchor") else "fastqc_rnaseq_"
        for key in ("id", "anchor"):
            value = kwargs.get(key)
            if isinstance(value, str):
                # Some native sections use self.anchor; others still use a
                # literal fastqc prefix. Normalize both exactly once.
                for native_prefix in (f"{self.anchor}_", "fastqc_"):
                    if value.startswith(native_prefix):
                        kwargs[key] = prefix + value.removeprefix(native_prefix)
                        break
        return super().add_section(*args, **kwargs)
