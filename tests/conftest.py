import os

os.environ.setdefault("MPLBACKEND", "Agg")

import pytest


class DummyLog:
    """Minimal logger stub matching vcf2gwas.utils.Logger's interface."""

    def __init__(self):
        self.messages = []
        self.errors = []
        self.warnings = []

    def print_log(self, text):
        self.messages.append(str(text))

    def just_log(self, text):
        self.messages.append(str(text))

    def error_log(self, text):
        self.errors.append(str(text))

    def warning_log(self, text):
        self.warnings.append(str(text))


@pytest.fixture
def dummy_log():
    return DummyLog()
