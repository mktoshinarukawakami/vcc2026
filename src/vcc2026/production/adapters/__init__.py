"""Adapters: external input formats -> NormalizedSubmissionSpec. Only adapters know file layouts."""
from .validation_abc import validation_abc_spec  # noqa: F401
from .mock_final import mock_final_spec  # noqa: F401
from .official_final import official_final_spec  # noqa: F401
