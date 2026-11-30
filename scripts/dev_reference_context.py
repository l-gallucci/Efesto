#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Efesto contributors.
"""Standalone entry point for the private reference-context implementation."""
import sys
from pathlib import Path

# Direct source-checkout use also works without an editable installation.
_source = Path(__file__).resolve().parents[1] / 'src'
if (_source / 'efesto').is_dir():
    sys.path.insert(0, str(_source))

from efesto._reference_context import *  # Preserve the standalone analysis API.

if __name__ == '__main__':
    main()
