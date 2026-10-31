"""miRNAScope design tokens and theme loader.

Single source of truth for the app's visual style. Two CSS files sit next to
this one:

    tokens.css   Design tokens: color/type/space/radius/shadow/border
                 primitives and semantic roles (--color-primary, --space-3...).
    theme.css    Theme: component-level tokens that consume tokens.css
                 (--card-background, --button-primary-background...).

Both are plain CSS custom properties — no component selectors — so injecting
them cannot collide with or override anything in components.py. Components
are free to start consuming `var(--...)` incrementally; nothing is forced.

Usage (call once, before any other component renders):

    from mirnascope.theme import inject_theme
    inject_theme()

See docs/design-tokens.md for what each token group is for and where it
should be used, and .streamlit/config.toml for the native Streamlit theme
mirror of the same primitive values.
"""

from __future__ import annotations

from functools import lru_cache
from pathlib import Path

import streamlit as st

__all__ = ["inject_theme", "get_theme_css"]

_THEME_DIR = Path(__file__).resolve().parent
_FILES = ("tokens.css", "theme.css")


@lru_cache(maxsize=1)
def get_theme_css() -> str:
    """Return the concatenated token + theme CSS as one string (cached)."""
    parts = []
    for name in _FILES:
        path = _THEME_DIR / name
        parts.append(f"/* ---- {name} ---- */\n{path.read_text(encoding='utf-8')}")
    return "\n".join(parts)


def inject_theme() -> None:
    """Inject the design-token and theme CSS custom properties.

    Safe to call multiple times per run (idempotent — it only ever adds the
    same <style> block). Call this before inject_styles() so the variables
    it defines exist before the rest of the stylesheet references them.
    """
    st.markdown(f"<style>\n{get_theme_css()}\n</style>", unsafe_allow_html=True)
