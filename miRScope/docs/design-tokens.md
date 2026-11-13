# miRScope design tokens

Practical reference for `mirscope/theme/tokens.css` and `theme.css`. Full
rationale and visual specimens live in the Design System doc; this is the
"which variable do I use" cheat sheet for writing code.

## How it fits together

```
Design System (visual reference)
        |
tokens.css   -- primitives + semantic tokens   (mirscope/theme/)
theme.css    -- component-level tokens, consumes tokens.css only
        |
inject_theme()   -- mirscope/theme/__init__.py, called from
                    components.py's inject_styles()
        |
components.py's existing CSS  -- unchanged for now; the legacy --bg/--text/
                                  --line/--muted/... aliases in its :root
                                  block now point at these tokens instead of
                                  repeating raw hex (see components.py:38-53)
```

`.streamlit/config.toml` mirrors the same primitive values through
Streamlit's own native theme engine (so built-in widgets — buttons, metrics,
success/warning/error banners, native chart color cycling — match too). TOML
can't reference CSS variables, so those hex values are duplicated there on
purpose; if a token's value changes, update both files.

**Every component (`.card`, `.metric-card`, badges, tables...) still uses its
original hard-coded CSS today.** This phase only establishes the token layer
and wires it in additively — no component was rewritten to consume tokens
yet. That's the next phase.

## Provenance tags

Every token in `tokens.css` is tagged in a comment:

| Tag | Meaning |
|---|---|
| **LIVE** | Exact value already rendered in the shipped app. |
| **PROPOSED** | Defined in the Design System, not yet wired into any component. |
| **PLACEHOLDER** | Not defined anywhere — an interim value is supplied but needs sign-off before a component relies on it. |

## Color — semantic

| Token | Value | Purpose | Use for |
|---|---|---|---|
| `--color-primary` | `#14b8a6` | Brand accent | Primary actions, active nav, key UI elements |
| `--color-primary-hover` | `#0d9488` | Hover step | *(proposed — no hover-color rule exists yet)* |
| `--color-primary-active` | `#0f766e` | Pressed/AA-text step | Teal used at body text size |
| `--color-secondary` | `#4B35A8` | Logo indigo | ⚠ Not used in-app yet — confirm before shipping |
| `--color-accent` | `#38bdf8` | Secondary accent | Hero molecule graphic, sidebar mark gradient |
| `--color-background` | `#edf3f7` | App canvas | Page background |
| `--color-surface` | `#ffffff` | Panel surface | Cards, tables, sidebar-adjacent panels |
| `--color-surface-elevated` | `#f8fafc` | Nested surface | Stat tiles inside a card |
| `--color-border` | `#dfe7ee` | Hairline | Every card/input/table border |
| `--color-text-primary` | `#0f172a` | Primary ink | Headings, values, body |
| `--color-text-secondary` | = `--color-text-muted` | ⚠ Placeholder alias | No true 3rd text tier exists yet |
| `--color-text-muted` | `#64748b` | Muted ink | Captions, deltas, table headers |
| `--color-success` | `#047857` | Good / Tier 1 | Low-impact variant, success states |
| `--color-warning` | `#b45309` | Warning / Tier 2 | Moderate-impact variant |
| `--color-error` | `#b91c1c` | Critical / Tier 3 | High-impact variant |
| `--color-info` | `#0ea5e9` | ⚠ Placeholder | No "info" role exists in the app yet |
| `--color-disabled` | `#64748b` @ 40% opacity | ⚠ Placeholder | Proposed baseline, unshipped |
| `--color-focus` | `#0d9488` | ⚠ Placeholder | Proposed 2px focus ring — **the app has no focus-visible styling anywhere today; this is the single highest-priority gap** |

## Scientific / bioinformatics tokens

| Token | Value | Status | Notes |
|---|---|---|---|
| `--color-wt` / `--color-reference` | `#14b8a6` | **LIVE** | What the shipped structure viewer renders today |
| `--color-variant` / `--color-mutant` | `#ef4444` | **LIVE** | ditto |
| `--color-ddg-negative` / `-positive` | `#0c4a6e` / `#7f1d1d` | Proposed | Diverging scale for signed ΔΔG (kcal/mol) |
| `--color-ddg-neutral` | `#e6ebee` | Proposed | Zero point |
| `--sequential-1..6` | teal ramp, light→dark | Proposed | Expression, base-pair probability, **conservation, GC content** — all reuse this one ramp by design (sequential = one hue for magnitude) |
| `--categorical-1..3` | teal / blue / magenta | Proposed | Identity (e.g. target-graph node type). **Capped at 3** — a validator run shows a 4th hue collides under color-vision deficiency once any two categories can sit adjacent. A 4th category folds into "Other," never a 4th hue. |
| `--motif-detected/-created/-destroyed` | = success/warning/error | Proposed | Realigned onto existing status tokens instead of a separate hue family |
| `--struct-stem/-terminal-loop/-internal-loop/-bulge/-multiloop/-unpaired` | blue / violet / cyan / indigo tints, gray-100 | **LIVE** | Fill of each nucleotide by structural element in the structure viewer (Region mode). Tints of primitives; hues from the brand board (Stem #3B82F6, Loop #A78BFA). |
| `--struct-arm-5p` / `--struct-arm-3p` | brand-teal / brand-indigo | **LIVE** | Translucent ribbons marking the mature arms, so arm and loop type are both visible |
| `--struct-seed` / `--struct-variant` | `#f59e0b` / `#ef4444` | **LIVE** | Seed (mature nt 2–8) fill; variant ring. Seed no longer collides with `--color-error`. |
| `--struct-pair-gc/-au/-gu/-other` | navy thick / blue medium / violet dotted / gray dashed | **LIVE** | Base pairs differ by colour and stroke style |
| `--struct-nt-a/-c/-g/-u`, `--struct-drosha`, `--struct-dicer` | viz tints; brand-indigo; viz-magenta-dark | **LIVE** | Nucleotide colour mode; processing-site arrows. `render_svg.STRUCT_PALETTE` mirrors every `--struct-*` value (checked by a test). |

## Typography, spacing, radius, shadow, borders

See the fully-commented `tokens.css` — every level/step has an inline
LIVE/PROPOSED/PLACEHOLDER tag and a source citation. Highlights:

- Only **one real heading level exists today** (`--text-h3`, the `.card`
  title). `--text-h1`, `--text-h2`, `--text-h4` are placeholders interpolated
  for naming completeness — do not treat their sizes as final.
- No monospace font is loaded anywhere yet (`--font-mono` is proposed).
  Sequences, genomic coordinates and ΔΔG values currently render in Inter.
- `--space-5` (18px) is odd-scale on purpose — it's the real, current
  spacer-`<div>` gap used five times in `app.py`, kept for fidelity rather
  than rounded.
- Radius/shadow scales (`--radius-*`, `--shadow-*`) are a 1:1 extraction of
  what's already shipped; no new values invented.

## Open items — needs a decision before components consume them

1. **Focus states.** Nothing in the app has keyboard-focus styling. `--color-focus` is a placeholder.
2. **RNA structure region/nucleotide/pair-type colors.** Genuinely undefined by the Design System; candidates above come from orphaned code and have a real collision with the status palette (seed=error-red, loop=success-green).
3. **"Mature miRNA" vs "precursor" region colors.** No value anywhere.
4. **`--color-secondary` (brand indigo) and `--color-info`.** Not used in the shipped app; confirm intended usage before wiring into a component.
5. **`chartSequentialColors` / `chartDivergingColors`** in `.streamlit/config.toml` are left unset — Streamlit requires exactly 10 stops each; the Design System only defines 6 and 5 respectively.
6. **Two dormant, inconsistent visual languages exist elsewhere in the repo** and were *not* folded into these tokens because they aren't part of the approved Design System:
   - `structural_analysis.py` (imported, but its plotting functions are never called from `app.py`) uses `Manrope` font and ink `#112C35` — different from everything else.
   - `structure_renderer.py` / `structure_calculator.py` / `structure_components.py` / `data_loader.py` are **not imported anywhere from `app.py`** — a fully separate, orphaned prototype with its own palette (source of the RNA-structure placeholders above).
7. **Dark mode is not defined for the product.** The primitive/semantic split is ready for it (`:root[data-theme="dark"]` can be added later); no dark values were invented here.
