"""Invalid input of the current MultiQC run, from the GCF small-RNA modules.

MultiQC catches module errors and, without `--strict`, still writes a report without the module. The small-RNA modules
therefore also record their errors here: `hooks.before_modules` clears them at the start of each run, and
`hooks.after_modules` stops the run with exit code 1 before a report is written. Errors are kept for the whole run,
also across repeated instances of a module.
"""

ERRORS = []  # (module, message)


class InputError(ValueError):
    """Invalid input, already recorded in ERRORS."""


def invalid(module, message):
    """Record an input error of `module` and return it as an exception to raise."""
    ERRORS.append((module, message))
    return InputError(message)


def summary():
    """One line per module: '<module>: invalid input: <message>; <message>'."""
    by_module = {}
    for module, message in ERRORS:
        by_module.setdefault(module, []).append(message)
    return " | ".join(f"{module}: invalid input: " + "; ".join(messages) for module, messages in by_module.items())
