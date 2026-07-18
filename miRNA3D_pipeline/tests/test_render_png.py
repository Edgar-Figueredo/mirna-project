"""Unit tests for scripts/05_render_png.py."""

from __future__ import annotations

import importlib
from pathlib import Path

from PIL import Image

render_png = importlib.import_module("05_render_png")


class TestConvertPngToTiff:
    def test_creates_tiff_file(self, tmp_path: Path) -> None:
        png_path = tmp_path / "in.png"
        tiff_path = tmp_path / "out.tiff"
        Image.new("RGB", (20, 20), color=(255, 0, 0)).save(png_path)

        render_png.convert_png_to_tiff(png_path, tiff_path, dpi=300)

        assert tiff_path.exists()
        with Image.open(tiff_path) as img:
            assert img.size == (20, 20)
            assert img.format == "TIFF"

    def test_preserves_dpi_metadata(self, tmp_path: Path) -> None:
        png_path = tmp_path / "in.png"
        tiff_path = tmp_path / "out.tiff"
        Image.new("RGB", (10, 10)).save(png_path)

        render_png.convert_png_to_tiff(png_path, tiff_path, dpi=300)

        with Image.open(tiff_path) as img:
            dpi = img.info.get("dpi")
            assert dpi is not None
            assert round(dpi[0]) == 300
