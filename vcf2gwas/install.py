"""
Copyright (C) 2021, Frank Vogt

This file is part of vcf2gwas.

vcf2gwas is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

vcf2gwas is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with vcf2gwas.  If not, see <https://www.gnu.org/licenses/>.
"""

from __future__ import annotations

import importlib.resources as pkg_resources
import os
import shutil


def main(target_dir: str | None = None, quiet: bool = False) -> str:
    """Copy packaged example input datasets into `<target_dir or CWD>/input/`."""
    dest_base = target_dir if target_dir is not None else os.getcwd()
    dest_input = os.path.join(dest_base, "input")
    if not quiet:
        print(f"Copying example input files to {dest_input}..")
    os.makedirs(dest_input, exist_ok=True)

    try:
        src_ref = pkg_resources.files("vcf2gwas").joinpath("input")
        with pkg_resources.as_file(src_ref) as src_path:
            for name in os.listdir(src_path):
                full_src = os.path.join(src_path, name)
                if os.path.isfile(full_src):
                    shutil.copy2(full_src, os.path.join(dest_input, name))
    except Exception:
        fallback_dir = os.path.join(os.path.dirname(__file__), "input")
        for name in os.listdir(fallback_dir):
            full_src = os.path.join(fallback_dir, name)
            if os.path.isfile(full_src):
                shutil.copy2(full_src, os.path.join(dest_input, name))

    return dest_input
