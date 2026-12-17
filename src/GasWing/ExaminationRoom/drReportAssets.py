"""
Shared helpers for the HTML reports written by ExaminationRoom.

Every report page and figure page refers to its assets by *relative* path so that the
reports work when opened straight from disk (file://) and keep working after
drOperationReportIndex copies them into the portable report directory.

Plotly is never pulled from a CDN: one copy of plotly.min.js is written per operation
output directory (<outDir>/00_report_assets/plotly.min.js) and every figure page links to it.
"""
## BASIC PYTHON LIBRARIES
import os
import html
import shutil
from os import path as p
from typing import Optional

## PLOTTING LIBRARIES
import plotly
import plotly.graph_objects as go

REPORT_ASSETS_DIRNAME = "00_report_assets"
REPORTERS_DIRNAME = "00_reporters_and_plots"
PLOTLY_JS_NAME = "plotly.min.js"
REPORT_CSS_NAME = "report_theme.css"
PLOT_HEIGHT = 780

PLOTLY_CONFIG = {"responsive": True, "displaylogo": False, "scrollZoom": True}

######################################################################################################
## Patient-monitor look shared by every figure: black screen, white graticule, phosphor traces.
## Keep these in step with the channel colours in report_theme.css.
MONITOR_BG = "#000000"
MONITOR_TEXT = "#d0d0d0"
MONITOR_BRIGHT = "#ffffff"
MONITOR_FONT = "Menlo, Consolas, 'DejaVu Sans Mono', 'Liberation Mono', monospace"
MONITOR_COLORS = {
    "green": "#39ff7a",
    "cyan": "#33e6ff",
    "yellow": "#ffe14d",
    "orange": "#ffa53d",
    "magenta": "#ff5cf0",
    "coral": "#ff7f50",
    "pink": "#ff9ecf",
    "red": "#ff4d5e",
}

_MONITOR_AXIS = dict(
    gridcolor="rgba(255, 255, 255, 0.15)",
    gridwidth=1,
    minor=dict(showgrid=True, gridcolor="rgba(255, 255, 255, 0.05)"),
    zeroline=False,
    showline=True,
    linecolor="rgba(255, 255, 255, 0.45)",
    ticks="outside",
    tickcolor="rgba(255, 255, 255, 0.45)",
    tickfont=dict(color=MONITOR_TEXT),
    title=dict(font=dict(color=MONITOR_TEXT)),
    automargin=True,
)

MONITOR_TEMPLATE = go.layout.Template(layout=dict(
    paper_bgcolor=MONITOR_BG,
    plot_bgcolor=MONITOR_BG,
    font=dict(family=MONITOR_FONT, color=MONITOR_TEXT, size=13),
    title=dict(font=dict(color=MONITOR_BRIGHT, size=16), x=0.01, xanchor="left"),
    colorway=list(MONITOR_COLORS.values()),
    xaxis=_MONITOR_AXIS,
    yaxis=_MONITOR_AXIS,
    hoverlabel=dict(bgcolor="#0a0a0a", bordercolor=MONITOR_BRIGHT,
                    font=dict(family=MONITOR_FONT, color=MONITOR_BRIGHT)),
    legend=dict(bgcolor="rgba(0,0,0,0)", font=dict(color=MONITOR_TEXT)),
))

## Traces with more points than this get no glow, to keep figure pages small
_GLOW_MAX_POINTS = 20000


def _with_trace_glow(fig: go.Figure) -> go.Figure:
    """
    Put a wide, faint copy of every solid line trace behind it, like the bloom of a phosphor
    screen. The halos skip hover, so hover labels and the CCS frame bridge only see real traces.
    """
    halos = []
    for trace in fig.data:
        if trace.type != "scatter" or "lines" not in (trace.mode or "lines"):
            continue
        line = trace.line
        if not line.color or line.dash not in (None, "solid") or (trace.opacity or 1) < 0.6:
            continue
        if trace.x is None or len(trace.x) > _GLOW_MAX_POINTS:
            continue
        halos.append(go.Scatter(
            x=trace.x, y=trace.y, xaxis=trace.xaxis, yaxis=trace.yaxis,
            mode="lines", line=dict(color=line.color, width=(line.width or 2) * 4, shape=line.shape),
            opacity=0.16, hoverinfo="skip", showlegend=False,
        ))
    if not halos:
        return fig
    glowing = go.Figure(data=halos + list(fig.data), layout=fig.layout)
    if fig.layout.showlegend is None:
        ## plotly shows a legend once there is more than one trace; the halos must not trigger it
        glowing.update_layout(showlegend=sum(t.showlegend is not False for t in fig.data) > 1)
    return glowing


def apply_monitor_style(fig: go.Figure) -> go.Figure:
    """Restyle a figure as a patient-monitor display (replaces any plotly_dark template)."""
    fig.update_layout(template=MONITOR_TEMPLATE)
    return _with_trace_glow(fig)


######################################################################################################
def assets_dir_for_step(stepDir: str) -> str:
    """<outDir>/<protein>/<step>  ->  <outDir>/00_report_assets"""
    return p.join(p.dirname(p.dirname(p.abspath(stepDir))), REPORT_ASSETS_DIRNAME)


######################################################################################################
def ensure_plotly_js(assetsDir: str) -> str:
    """Write plotly.min.js (from the installed plotly package) into assetsDir once."""
    os.makedirs(assetsDir, exist_ok=True)
    plotlyJsPath = p.join(assetsDir, PLOTLY_JS_NAME)
    if not p.isfile(plotlyJsPath) or p.getsize(plotlyJsPath) == 0:
        tmpPath = f"{plotlyJsPath}.{os.getpid()}.tmp"
        with open(tmpPath, "w", encoding="utf-8") as jsFile:
            jsFile.write(plotly.offline.get_plotlyjs())
        os.replace(tmpPath, plotlyJsPath)   ## atomic, safe when several workers race
    return plotlyJsPath


######################################################################################################
def copy_report_css(reportDir: str) -> str:
    """Copy report_theme.css next to a report page and return its href."""
    os.makedirs(reportDir, exist_ok=True)
    shutil.copy2(p.join(p.dirname(__file__), REPORT_CSS_NAME), p.join(reportDir, REPORT_CSS_NAME))
    return REPORT_CSS_NAME


######################################################################################################
def find_reporter_file(stepDir: str, fileName: str) -> Optional[str]:
    """drCheckup.tidy_up moves CSVs into 00_reporters_and_plots; look there first, then in stepDir."""
    for candidate in (p.join(stepDir, REPORTERS_DIRNAME, fileName), p.join(stepDir, fileName)):
        if p.isfile(candidate):
            return candidate
    return None


######################################################################################################
## Posts the hovered/clicked point's frame token to the parent report (used by the CCS pixel map viewer).
## customdata[0] holds the token: a row index for trajectory frames or "cluster_<n>" for centroids.
_HOVER_BRIDGE_JS = """
(function () {
    function tokenFor(point) {
        if (!point) { return null; }
        var data = point.customdata;
        var token = Array.isArray(data) ? data[0] : data;
        return (token === null || token === undefined) ? null : String(token);
    }
    function send(eventData) {
        if (!eventData || !eventData.points || !eventData.points.length) { return; }
        var token = tokenFor(eventData.points[0]);
        if (token && window.parent && window.parent !== window) {
            window.parent.postMessage({ type: 'ccs-frame-hover', frameToken: token }, '*');
        }
    }
    document.querySelectorAll('.plotly-graph-div').forEach(function (plotDiv) {
        if (typeof plotDiv.on === 'function') {
            plotDiv.on('plotly_hover', send);
            plotDiv.on('plotly_click', send);
        }
    });
})();
"""


def write_plotly_figure(fig: go.Figure,
                        plotPath: str,
                        assetsDir: str,
                        background: str = MONITOR_BG,
                        hoverBridge: bool = False) -> str:
    """
    Write a Plotly figure as a standalone HTML page that loads plotly.min.js from assetsDir.

    Args:
        fig: The figure to write
        plotPath: Where to write the figure page
        assetsDir: Directory holding plotly.min.js (created if needed)
        background: Page background colour, matched to the figure
        hoverBridge: Post hovered points to the parent page (CCS pixel map viewer)
    Returns:
        str: plotPath
    """
    os.makedirs(p.dirname(plotPath), exist_ok=True)
    plotlyJsPath = ensure_plotly_js(assetsDir)
    plotlySrc = p.relpath(plotlyJsPath, p.dirname(plotPath)).replace(os.sep, "/")

    fig = apply_monitor_style(fig)
    fig.update_layout(autosize=True)
    plotDiv = fig.to_html(full_html=False, include_plotlyjs=False,
                          config=PLOTLY_CONFIG, default_height="100%", default_width="100%")
    bridge = f"<script>{_HOVER_BRIDGE_JS}</script>" if hoverBridge else ""
    title = fig.layout.title.text if fig.layout.title and fig.layout.title.text else "Plot"

    page = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{html.escape(str(title))}</title>
<style>
html, body {{ margin: 0; padding: 0; width: 100%; height: 100%; overflow: hidden; background: {background}; }}
#plot-root, #plot-root > div {{ width: 100%; height: 100%; min-height: 320px; }}
</style>
<script src="{plotlySrc}"></script>
</head>
<body>
<div id="plot-root">
{plotDiv}
</div>
{bridge}
</body>
</html>
"""
    with open(plotPath, "w", encoding="utf-8") as plotFile:
        plotFile.write(page)
    return plotPath
