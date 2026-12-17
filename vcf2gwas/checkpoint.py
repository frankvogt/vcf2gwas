from __future__ import annotations

import hashlib
import json
import os
import shutil
from collections.abc import Sequence
from typing import Any


class CheckpointManager:
    """Manage deterministic stage caches under Output/.vcf2gwas_cache/ for --resume runs."""

    def __init__(self, output_dir: str, enabled: bool = False) -> None:
        self.enabled = enabled
        self.cache_root = os.path.join(output_dir, "Output", ".vcf2gwas_cache")

    @staticmethod
    def hash_params(params: dict[str, Any], file_paths: Sequence[str | None] = ()) -> str:
        """Build a short deterministic SHA-256 key from parameters and file stat metadata."""
        file_meta: list[dict[str, Any]] = []
        for path in file_paths:
            if path is None:
                continue
            abs_p = os.path.abspath(path)
            if os.path.exists(abs_p):
                st = os.stat(abs_p)
                file_meta.append({"path": abs_p, "size": st.st_size, "mtime_ns": st.st_mtime_ns})
            else:
                file_meta.append({"path": abs_p, "missing": True})
        payload = json.dumps({"params": params, "files": file_meta}, sort_keys=True, default=str)
        return hashlib.sha256(payload.encode("utf-8")).hexdigest()[:16]

    def _stage_dir(self, stage: str, key: str) -> str:
        return os.path.join(self.cache_root, stage, key)

    def _write_manifest(self, stage_dir: str, meta: dict[str, Any]) -> None:
        manifest_path = os.path.join(stage_dir, "manifest.json")
        with open(manifest_path, "w", encoding="utf-8") as fh:
            json.dump(meta, fh, indent=2, sort_keys=True, default=str)

    def get_cached_file(self, stage: str, key: str, filename: str) -> str | None:
        """Return cached file path if enabled and present."""
        if not self.enabled:
            return None
        candidate = os.path.join(self._stage_dir(stage, key), filename)
        manifest = os.path.join(self._stage_dir(stage, key), "manifest.json")
        if os.path.isfile(candidate) and os.path.isfile(manifest):
            return candidate
        return None

    def save_file(
        self,
        stage: str,
        key: str,
        src_path: str,
        filename: str,
        metadata: dict[str, Any] | None = None,
    ) -> str:
        """Copy `src_path` into the stage cache when enabled."""
        if not self.enabled or not os.path.isfile(src_path):
            return src_path
        stage_dir = self._stage_dir(stage, key)
        os.makedirs(stage_dir, exist_ok=True)
        dst = os.path.join(stage_dir, filename)
        shutil.copy2(src_path, dst)
        self._write_manifest(stage_dir, {"stage": stage, "key": key, "filename": filename, **(metadata or {})})
        return dst

    def get_cached_bed(self, key: str, prefix_name: str = "cached") -> str | None:
        """Return cached PLINK BED prefix if .bed/.bim/.fam are all cached."""
        if not self.enabled:
            return None
        stage_dir = self._stage_dir("plink_bed", key)
        manifest = os.path.join(stage_dir, "manifest.json")
        prefix = os.path.join(stage_dir, prefix_name)
        if os.path.isfile(manifest) and all(os.path.isfile(f"{prefix}.{ext}") for ext in ("bed", "bim", "fam")):
            return prefix
        return None

    def save_bed(
        self,
        key: str,
        src_prefix: str,
        prefix_name: str = "cached",
        metadata: dict[str, Any] | None = None,
    ) -> None:
        """Cache pre-edit PLINK .bed/.bim/.fam files when enabled."""
        if not self.enabled:
            return
        if not all(os.path.isfile(f"{src_prefix}.{ext}") for ext in ("bed", "bim", "fam")):
            return
        stage_dir = self._stage_dir("plink_bed", key)
        os.makedirs(stage_dir, exist_ok=True)
        dst_prefix = os.path.join(stage_dir, prefix_name)
        for ext in ("bed", "bim", "fam"):
            shutil.copy2(f"{src_prefix}.{ext}", f"{dst_prefix}.{ext}")
        self._write_manifest(stage_dir, {"stage": "plink_bed", "key": key, "prefix": prefix_name, **(metadata or {})})
