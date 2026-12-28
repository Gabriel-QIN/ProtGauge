"""Self-contained HTML report generator for ProtGauge benchmark runs."""

from __future__ import annotations

import html
from pathlib import Path
from typing import Any

import pandas as pd


def _fmt(val: Any, decimals: int = 3) -> str:
    if val is None or (isinstance(val, float) and pd.isna(val)):
        return "—"
    if isinstance(val, (int, float)):
        if abs(val) >= 1000:
            return f"{val:,.1f}"
        return f"{val:.{decimals}f}"
    return html.escape(str(val))


def _build_summary_from_long(long_df: pd.DataFrame) -> pd.DataFrame:
    if long_df.empty:
        return pd.DataFrame()
    if "method" not in long_df.columns:
        long_df = long_df.copy()
        long_df["method"] = "default"
    rows = []
    for (method, metric_name), grp in long_df.groupby(["method", "metric_name"], sort=True):
        ok = grp[grp["status"] == "ok"]["value"].dropna()
        n_total = len(grp)
        n_ok = int(ok.count())
        n_missing = int((grp["status"] == "missing_input").sum())
        n_error = int(grp["status"].isin(["compute_error", "dependency_error"]).sum())
        unit = grp["unit"].dropna().iloc[0] if not grp["unit"].dropna().empty else ""
        rows.append(
            {
                "method": method,
                "metric_name": metric_name,
                "n_total": n_total,
                "n_ok": n_ok,
                "n_missing": n_missing,
                "n_error": n_error,
                "mean": float(ok.mean()) if n_ok else None,
                "std": float(ok.std(ddof=1)) if n_ok > 1 else (0.0 if n_ok == 1 else None),
                "median": float(ok.median()) if n_ok else None,
                "min": float(ok.min()) if n_ok else None,
                "max": float(ok.max()) if n_ok else None,
                "direction": grp["direction"].iloc[0] if "direction" in grp.columns else "",
                "unit": unit,
            }
        )
    return pd.DataFrame(rows)


def _render_summary_table(summary_df: pd.DataFrame) -> str:
    if summary_df.empty:
        return "<p class='muted'>No summary metrics available.</p>"

    # Identify best method per metric when multiple methods exist
    best_keys: set[tuple[str, str]] = set()
    methods = summary_df["method"].unique()
    if len(methods) > 1:
        for metric_name, grp in summary_df.groupby("metric_name"):
            valid = grp.dropna(subset=["mean"])
            if valid.empty:
                continue
            direction = str(valid["direction"].iloc[0]) if "direction" in valid.columns else ""
            if direction == "higher_better":
                best_row = valid.loc[valid["mean"].idxmax()]
                best_keys.add((str(best_row["method"]), str(metric_name)))
            elif direction == "lower_better":
                best_row = valid.loc[valid["mean"].idxmin()]
                best_keys.add((str(best_row["method"]), str(metric_name)))

    rows_html = []
    for _, r in summary_df.iterrows():
        m = str(r.get("method", "default"))
        mn = str(r.get("metric_name", ""))
        direction = str(r.get("direction", ""))
        arrow = {"higher_better": "↑", "lower_better": "↓"}.get(direction, "·")
        cls = " class='best'" if (m, mn) in best_keys else ""
        mean_str = _fmt(r.get("mean"))
        std_str = _fmt(r.get("std"))
        mean_std = f"{mean_str} ± {std_str}" if mean_str != "—" and std_str != "—" else mean_str
        ci_low = _fmt(r.get("ci95_low"))
        ci_high = _fmt(r.get("ci95_high"))
        ci_str = f"[{ci_low}, {ci_high}]" if ci_low != "—" and ci_high != "—" else "—"
        rows_html.append(
            f"<tr{cls}>"
            f"<td>{html.escape(m)}</td>"
            f"<td><code>{html.escape(mn)}</code></td>"
            f"<td class='center'>{arrow}</td>"
            f"<td class='num'>{mean_std}</td>"
            f"<td class='num'>{ci_str}</td>"
            f"<td class='num'>{_fmt(r.get('median'))}</td>"
            f"<td class='num'>{_fmt(r.get('min'))}</td>"
            f"<td class='num'>{_fmt(r.get('max'))}</td>"
            f"<td class='num'>{int(r.get('n_ok', 0))}/{int(r.get('n_total', 0))}</td>"
            f"<td>{html.escape(str(r.get('unit', '') or ''))}</td>"
            f"</tr>"
        )

    return (
        "<table id='summaryTable' class='sortable'>"
        "<thead><tr>"
        "<th>Method</th><th>Metric</th><th>Dir</th><th>Mean ± Std</th><th>95% CI</th>"
        "<th>Median</th><th>Min</th><th>Max</th><th>OK/Total</th><th>Unit</th>"
        "</tr></thead>"
        f"<tbody>{''.join(rows_html)}</tbody></table>"
    )


def _render_wide_table(wide_df: pd.DataFrame) -> str:
    if wide_df.empty:
        return "<p class='muted'>No per-sample wide results available.</p>"
    cols = list(wide_df.columns)
    thead = "".join(f"<th>{html.escape(str(c))}</th>" for c in cols)
    rows_html = []
    for _, r in wide_df.head(500).iterrows():
        cells = []
        for c in cols:
            v = r[c]
            if isinstance(v, float):
                cells.append(f"<td class='num'>{_fmt(v)}</td>")
            else:
                cells.append(f"<td>{html.escape(str(v)) if pd.notna(v) else '—'}</td>")
        rows_html.append(f"<tr>{''.join(cells)}</tr>")
    note = (
        f"<p class='muted'>Showing first 500 of {len(wide_df)} rows. See CSV for full data.</p>"
        if len(wide_df) > 500
        else ""
    )
    return (
        "<div class='table-scroll'>"
        "<table id='wideTable' class='sortable'>"
        f"<thead><tr>{thead}</tr></thead>"
        f"<tbody>{''.join(rows_html)}</tbody></table></div>{note}"
    )


def _render_batch_metrics(batch_metrics: dict[str, dict[str, float]] | None) -> str:
    if not batch_metrics:
        return ""
    all_keys: list[str] = []
    for d in batch_metrics.values():
        for k in d:
            if k not in all_keys:
                all_keys.append(k)
    if not all_keys:
        return ""
    thead = "<th>Method</th>" + "".join(f"<th>{html.escape(k)}</th>" for k in all_keys)
    rows_html = []
    for method, d in sorted(batch_metrics.items()):
        cells = f"<td>{html.escape(method)}</td>" + "".join(
            f"<td class='num'>{_fmt(d.get(k))}</td>" for k in all_keys
        )
        rows_html.append(f"<tr>{cells}</tr>")
    return (
        "<section><h2>Ensemble / Batch Metrics</h2>"
        f"<table><thead><tr>{thead}</tr></thead>"
        f"<tbody>{''.join(rows_html)}</tbody></table></section>"
    )


def _render_diagnostics(long_df: pd.DataFrame) -> str:
    if long_df.empty or "status" not in long_df.columns:
        return ""
    issues = long_df[long_df["status"] != "ok"]
    if issues.empty:
        return "<section><h2>Diagnostics</h2><p class='ok'>All metric evaluations succeeded with no errors or missing inputs.</p></section>"
    grouped = (
        issues.groupby(["metric_name", "status"], dropna=False)
        .size()
        .reset_index(name="count")
        .sort_values("count", ascending=False)
    )
    rows_html = []
    for _, r in grouped.iterrows():
        sample_msg = issues[
            (issues["metric_name"] == r["metric_name"]) & (issues["status"] == r["status"])
        ]["error_message"].dropna()
        msg = str(sample_msg.iloc[0]) if not sample_msg.empty else ""
        rows_html.append(
            f"<tr><td><code>{html.escape(str(r['metric_name']))}</code></td>"
            f"<td><span class='badge badge-{html.escape(str(r['status']))}'>{html.escape(str(r['status']))}</span></td>"
            f"<td class='num'>{int(r['count'])}</td>"
            f"<td>{html.escape(msg[:180])}</td></tr>"
        )
    return (
        "<section><h2>Diagnostics (Missing Inputs / Errors)</h2>"
        "<table><thead><tr><th>Metric</th><th>Status</th><th>Count</th><th>Example Message</th></tr></thead>"
        f"<tbody>{''.join(rows_html)}</tbody></table></section>"
    )


def _render_comparisons(comparisons_df: pd.DataFrame | None) -> str:
    if comparisons_df is None or comparisons_df.empty:
        return ""
    rows_html = []
    for _, r in comparisons_df.iterrows():
        sig = bool(r.get("significant_005", False))
        cls = " class='best'" if sig else ""
        pval = r.get("p_value")
        pstr = f"{pval:.3e}" if isinstance(pval, float) and pval < 0.001 else _fmt(pval, 4)
        rows_html.append(
            f"<tr{cls}>"
            f"<td><code>{html.escape(str(r.get('metric_name', '')))}</code></td>"
            f"<td>{html.escape(str(r.get('method_a', '')))} vs {html.escape(str(r.get('method_b', '')))}</td>"
            f"<td class='num'>{_fmt(r.get('mean_a'))}</td>"
            f"<td class='num'>{_fmt(r.get('mean_b'))}</td>"
            f"<td class='num'>{_fmt(r.get('delta_mean'))}</td>"
            f"<td class='num'>{pstr}</td>"
            f"<td class='center'>{'Yes' if sig else 'No'}</td>"
            f"</tr>"
        )
    return (
        "<section><h2>Statistical Method Comparison (Mann-Whitney U)</h2>"
        "<table class='sortable'><thead><tr>"
        "<th>Metric</th><th>Comparison</th><th>Mean A</th><th>Mean B</th>"
        "<th>Δ Mean</th><th>p-value</th><th>p &lt; 0.05</th>"
        f"</tr></thead><tbody>{''.join(rows_html)}</tbody></table></section>"
    )


def generate_html_report(
    long_df: pd.DataFrame,
    output_path: str | Path,
    *,
    summary_df: pd.DataFrame | None = None,
    wide_df: pd.DataFrame | None = None,
    batch_metrics: dict[str, dict[str, float]] | None = None,
    comparisons_df: pd.DataFrame | None = None,
    title: str = "ProtGauge Benchmark Report",
) -> Path:
    """Write a self-contained HTML benchmark report to ``output_path``."""
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    if summary_df is None:
        summary_df = _build_summary_from_long(long_df)

    if wide_df is None and not long_df.empty:
        sample_rows = long_df[long_df["status"] == "ok"].copy()
        if not sample_rows.empty:
            idx_cols = ["sample_id"] + (["method"] if "method" in sample_rows.columns else [])
            wide_df = sample_rows.pivot_table(
                index=idx_cols, columns="metric_name", values="value", aggfunc="mean"
            ).reset_index()
            wide_df.columns.name = None
        else:
            wide_df = pd.DataFrame()
    elif wide_df is None:
        wide_df = pd.DataFrame()

    n_samples = (
        int(long_df["sample_id"].nunique())
        if "sample_id" in long_df.columns and not long_df.empty
        else 0
    )
    n_methods = (
        int(long_df["method"].nunique())
        if "method" in long_df.columns and not long_df.empty
        else (1 if n_samples else 0)
    )
    n_metrics = (
        int(long_df["metric_name"].nunique())
        if "metric_name" in long_df.columns and not long_df.empty
        else 0
    )
    ok_rate = (
        100.0 * (long_df["status"] == "ok").sum() / len(long_df)
        if "status" in long_df.columns and len(long_df) > 0
        else 0.0
    )

    page = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<meta name="viewport" content="width=device-width, initial-scale=1" />
<title>{html.escape(title)}</title>
<style>
  :root {{
    --bg: #f8fafc; --card: #ffffff; --text: #0f172a; --muted: #64748b;
    --border: #e2e8f0; --accent: #2563eb; --best: #ecfdf5; --best-text: #065f46;
  }}
  * {{ box-sizing: border-box; }}
  body {{ margin: 0; font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; background: var(--bg); color: var(--text); line-height: 1.5; }}
  .container {{ max-width: 1320px; margin: 0 auto; padding: 28px 24px 60px; }}
  header {{ margin-bottom: 24px; }}
  h1 {{ margin: 0 0 6px; font-size: 26px; letter-spacing: -0.02em; }}
  h2 {{ margin: 0 0 12px; font-size: 18px; }}
  .subtitle {{ color: var(--muted); font-size: 14px; }}
  .kpi-grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(180px, 1fr)); gap: 14px; margin-bottom: 24px; }}
  .kpi {{ background: var(--card); border: 1px solid var(--border); border-radius: 10px; padding: 16px 18px; }}
  .kpi .label {{ font-size: 12px; text-transform: uppercase; letter-spacing: 0.05em; color: var(--muted); }}
  .kpi .val {{ font-size: 26px; font-weight: 700; margin-top: 4px; color: var(--accent); }}
  section {{ background: var(--card); border: 1px solid var(--border); border-radius: 10px; padding: 20px; margin-bottom: 20px; }}
  .toolbar {{ display: flex; gap: 12px; margin-bottom: 12px; flex-wrap: wrap; }}
  input.search {{ padding: 7px 12px; border: 1px solid var(--border); border-radius: 6px; min-width: 260px; font-size: 14px; }}
  .table-scroll {{ overflow-x: auto; }}
  table {{ width: 100%; border-collapse: collapse; font-size: 13px; }}
  th, td {{ padding: 8px 10px; border-bottom: 1px solid var(--border); text-align: left; white-space: nowrap; }}
  th {{ background: #f1f5f9; font-weight: 600; cursor: pointer; user-select: none; position: sticky; top: 0; }}
  th:hover {{ background: #e2e8f0; }}
  td.num {{ text-align: right; font-variant-numeric: tabular-nums; }}
  td.center {{ text-align: center; }}
  tr.best {{ background: var(--best); color: var(--best-text); font-weight: 600; }}
  code {{ font-family: ui-monospace, SFMono-Regular, Menlo, monospace; font-size: 12px; }}
  .muted {{ color: var(--muted); font-size: 13px; }}
  .ok {{ color: #059669; font-weight: 500; }}
  .badge {{ display: inline-block; padding: 2px 7px; border-radius: 999px; font-size: 11px; font-weight: 600; }}
  .badge-missing_input {{ background: #fef3c7; color: #92400e; }}
  .badge-compute_error, .badge-dependency_error {{ background: #fee2e2; color: #991b1b; }}
  .badge-not_applicable {{ background: #e2e8f0; color: #475569; }}
</style>
</head>
<body>
<div class="container">
  <header>
    <h1>{html.escape(title)}</h1>
    <div class="subtitle">Generated by ProtGauge — click any table header to sort.</div>
  </header>

  <div class="kpi-grid">
    <div class="kpi"><div class="label">Samples</div><div class="val">{n_samples}</div></div>
    <div class="kpi"><div class="label">Methods</div><div class="val">{n_methods}</div></div>
    <div class="kpi"><div class="label">Metrics</div><div class="val">{n_metrics}</div></div>
    <div class="kpi"><div class="label">OK Rate</div><div class="val">{ok_rate:.1f}%</div></div>
  </div>

  {_render_batch_metrics(batch_metrics)}

  {_render_comparisons(comparisons_df)}

  <section>
    <h2>Summary Comparison</h2>
    <div class="toolbar">
      <input class="search" type="search" placeholder="Filter summary by method or metric..." oninput="filterTable('summaryTable', this.value)" />
    </div>
    {_render_summary_table(summary_df)}
  </section>

  <section>
    <h2>Per-Sample Results</h2>
    <div class="toolbar">
      <input class="search" type="search" placeholder="Filter samples..." oninput="filterTable('wideTable', this.value)" />
    </div>
    {_render_wide_table(wide_df)}
  </section>

  {_render_diagnostics(long_df)}
</div>
<script>
function filterTable(tableId, query) {{
  const table = document.getElementById(tableId);
  if (!table) return;
  const q = query.toLowerCase();
  for (const row of table.tBodies[0].rows) {{
    row.style.display = row.textContent.toLowerCase().includes(q) ? '' : 'none';
  }}
}}
document.querySelectorAll('table.sortable th').forEach((th, colIdx) => {{
  let asc = true;
  th.addEventListener('click', () => {{
    const tbody = th.closest('table').tBodies[0];
    const rows = Array.from(tbody.rows);
    rows.sort((a, b) => {{
      const av = a.cells[colIdx]?.textContent.trim() ?? '';
      const bv = b.cells[colIdx]?.textContent.trim() ?? '';
      const an = parseFloat(av.replace(/,/g, ''));
      const bn = parseFloat(bv.replace(/,/g, ''));
      if (!isNaN(an) && !isNaN(bn)) return asc ? an - bn : bn - an;
      return asc ? av.localeCompare(bv) : bv.localeCompare(av);
    }});
    asc = !asc;
    rows.forEach(r => tbody.appendChild(r));
  }});
}});
</script>
</body>
</html>
"""
    out.write_text(page, encoding="utf-8")
    return out
