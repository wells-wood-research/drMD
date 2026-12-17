"""CCS report rendering helpers for ExaminationRoom."""

import os
from os import path as p
from typing import Optional

import pandas as pd
from jinja2 import Environment, FileSystemLoader
import numpy as np
from PIL import Image
from ExaminationRoom import drLogger, drReportAssets
from UtilitiesCloset.drCustomClasses import FilePath, DirectoryPath
import plotly.express as px
import plotly.figure_factory as ff
from scipy.stats import gaussian_kde

REPORT_PLOT_HEIGHT = 780
# fraction of Scott's-rule bandwidth used for the CCS KDE; smaller values resolve more peaks
KDE_BANDWIDTH_SCALE = 0.5


def interactive_ccs_over_time(df, logTimeUnit, stride):

    # Remove any leading/trailing whitespace from column names
    df = df.copy()
    df = df.reset_index(drop=True)
    df.columns = df.columns.str.strip()

    df["Frame ID"] = df.index
    df["Frame Token"] = df["Frame ID"].astype(str)
    # Human-friendly filename for each frame's binary pixel map. Must match
    # the actual on-disk filenames built in create_ccs_report_html, which are
    # named by original (pre-stride) frame number, i.e. row index * stride --
    # not the raw row index -- since only every `stride`-th frame gets saved.
    df["Frame File"] = df["Frame ID"].apply(lambda i: f"frame_{int(i) * (stride or 1)}.bin")


    # Row-position identifier, used by the report's JS to look up each
    # point's binary pixel map image. Must stay in sync with the "Frame ID"
    # keys used to build ccsPixelMapMap in create_ccs_report_html.

    # Interactive scatter plot
    fig = px.scatter(
    df,
    x=f"Time ({logTimeUnit})",
    y="CCS (Å²)",
    title="CCS over Time",
    custom_data=["Frame Token"],
    labels={
        f"Time ({logTimeUnit})": f"Time ({logTimeUnit})",
        "CCS (Å²)": "CCS (Å²)",
    },
    hover_data={
            # Placed first so it lands at customdata[0] for the pixel-map viewer.
            "Frame File": True,
            "Frame ID": True,
            f"Time ({logTimeUnit})": ":.2f",
            "CCS (Å²)": ":.2f",
        },
    )   

    # Connect points in time
    fig.update_traces(
    mode="lines+markers",
    line=dict(color="#33e6ff", width=1.5),
    marker=dict(size=6, color="#33e6ff"),
    )

    fig.update_layout(
    template="plotly_dark",
    hovermode="x unified",
    height=REPORT_PLOT_HEIGHT,
    )
    return fig


def create_kmeans_plot(df, kmeans, logTimeUnit, stride):

    df = df.copy()
    df = df.reset_index(drop=True)
    df.columns = df.columns.str.strip()

    df["Frame ID"] = df.index
    df["Frame Token"] = df["Frame ID"].astype(str)
    # Human-friendly filename for each frame's binary pixel map
    df["Frame File"] = df["Frame ID"].apply(lambda i: f"frame_{int(i) * (stride or 1)}.bin")
    # Cluster as a string so Plotly treats it as a discrete/qualitative
    # variable (one color swatch per cluster) rather than a continuous one.
    # Shift cluster labels so they start at 1 instead of 0 for user-facing
    # labels and filenames (cluster_1.gif, cluster_2.gif, ...).
    df["Cluster"] = (kmeans.labels_.astype(int) + 1).astype(str)

    # Cluster labels are 0..k-1, matching the row order of kmeans.cluster_centers_
    orderedClusters = sorted(df["Cluster"].unique(), key=int)
    palette = px.colors.qualitative.G10
    colorMap = {cluster: palette[i % len(palette)] for i, cluster in enumerate(orderedClusters)}

    fig = px.scatter(
        df,
        x="CCS (Å²)",
        y="Radius of Gyration (Å)",
        color="Cluster",
        category_orders={"Cluster": orderedClusters},
        color_discrete_map=colorMap,
        title="KMeans Clustering",
        custom_data=["Frame Token"],
        labels={
            "CCS (Å²)": "CCS (Å²)",
            "Radius of Gyration (Å)": "Radius of Gyration (Å)",
            "Cluster": "Cluster",
        },
        hover_data={
            # Placed first so it lands at customdata[0] for the pixel-map viewer.
            "Frame File": True,
            "Frame ID": True,
            f"Time ({logTimeUnit})": True,
            "CCS (Å²)": ":.2f",
        },
    )

    ## px.scatter makes one trace per cluster with its own customdata ([Frame Token, ...] per point);
    ## overriding customdata here would give every trace the full frame list and mismatch hover frames
    fig.update_traces(marker=dict(size=7))

    # Plot each cluster centroid in the same color as its cluster's points.
    # Assumes kmeans was fit on ["CCS (Å²)", "Radius of Gyration (Å)"], in
    # that order, so cluster_centers_ columns line up with the x/y axes above.
    centers = kmeans.cluster_centers_
    for clusterIdx, (centerX, centerY) in enumerate(centers):
        # `clusterIdx` is 0-based here; user-visible cluster labels are
        # 1-based, so increment when constructing labels/filenames.
        clusterLabel = str(clusterIdx + 1)
        if clusterLabel not in colorMap:
            continue
        fig.add_scatter(
            x=[centerX],
            y=[centerY],
            mode="markers",
            marker=dict(
                symbol="x",
                size=16,
                color=colorMap[clusterLabel],
                line=dict(width=2, color="white"),
            ),
            name=f"Centroid {clusterLabel}",
            showlegend=False,
            hovertemplate=(
                f"Cluster {clusterLabel} centroid<br>"
                "CCS: %{x:.2f}<br>Radius of Gyration: %{y:.2f}<extra></extra>"
            ),
            # customdata uses the mapping key used in `ccsPixelMapMap`.
            customdata=[[f"cluster_{clusterIdx+1}" ]],
        )

    # Dummy trace so the legend explains what the "x" markers mean, since the
    # per-cluster centroid traces above are hidden from the legend to avoid
    # duplicating each cluster's entry.
    fig.add_scatter(
        x=[None],
        y=[None],
        mode="markers",
        marker=dict(symbol="x", size=12, color="white", line=dict(width=2, color="white")),
        name="Cluster Centroid",
        showlegend=True,
    )

    fig.update_layout(
        template="plotly_dark",
        height=REPORT_PLOT_HEIGHT,
        legend=dict(
            title="Cluster",
            orientation="h",
            yanchor="top",
            y=-0.25,
            xanchor="center",
            x=0.5,
        ),
        margin=dict(b=110),
    )

    return fig


def create_kde_plot(df, logTimeUnit):

    df = df.copy()
    df.columns = df.columns.str.strip()

    ccsValues = df["CCS (Å²)"].dropna()

    # create_distplot needs at least a couple of distinct points to fit a KDE
    if len(ccsValues) < 2 or ccsValues.nunique() < 2:
        fig = px.scatter(title="CCS Density (insufficient data for KDE)")
        fig.update_layout(template="plotly_dark", height=REPORT_PLOT_HEIGHT)
        return fig

    fig = ff.create_distplot(
        [ccsValues.tolist()],
        group_labels=["CCS (Å²)"],
        colors=["#39ff7a"],
        show_hist=False,
        show_rug=True,
    )

    # create_distplot doesn't expose bandwidth, so swap its curve for a narrower KDE
    kde = gaussian_kde(ccsValues.to_numpy())
    kde.set_bandwidth(kde.factor * KDE_BANDWIDTH_SCALE)
    xGrid = np.linspace(ccsValues.min(), ccsValues.max(), 1000)
    fig.data[0].x = xGrid
    fig.data[0].y = kde(xGrid)

    fig.update_layout(
        template="plotly_dark",
        title="CCS Kernel Density Estimate",
        xaxis_title="CCS (Å²)",
        yaxis_title="Density",
        height=REPORT_PLOT_HEIGHT,
        showlegend=False,
    )

    return fig


def create_ccs_report_html(
    ccsDir: DirectoryPath,
    rawCsv: FilePath,
    kmeansData,
    gas: Optional[str] =None,
    logTimeUnit: Optional[str] = None,
    stride: Optional[int] = None,
) -> Optional[FilePath]:
    """Render the CCS HTML report from the CCS report template."""
    if not p.exists(rawCsv):
        drLogger.log_info(f"CCS report CSV missing: {rawCsv}. Skipping HTML report generation.", True)
        return None
    ccsDf = pd.read_csv(rawCsv)
    ## reports written before the radius of gyration unit was corrected have it labelled in Å²
    ccsDf.columns = ccsDf.columns.str.strip()
    ccsDf = ccsDf.rename(columns={"Radius of Gyration (Å²)": "Radius of Gyration (Å)"})
    plotDir = p.join(ccsDir, "00_plotly_plots")
    ## <outDir>/00_ccs_analysis/<protein>/<step>  ->  <outDir>/00_report_assets
    assetsDir = p.join(p.dirname(p.dirname(p.dirname(p.abspath(ccsDir)))), drReportAssets.REPORT_ASSETS_DIRNAME)

    ccsPlotPath = p.join(plotDir, "ccs_over_time_plot.html")
    drReportAssets.write_plotly_figure(interactive_ccs_over_time(ccsDf, logTimeUnit, stride),
                                       ccsPlotPath, assetsDir, hoverBridge=True)
    ## kmeansData is None when there were too few frames to cluster
    kmeansPlotPath = None
    if kmeansData is not None:
        kmeansPlotPath = p.join(plotDir, "kmeans_plot.html")
        drReportAssets.write_plotly_figure(create_kmeans_plot(ccsDf, kmeansData, logTimeUnit, stride),
                                           kmeansPlotPath, assetsDir, hoverBridge=True)
    kdePlotPath = p.join(plotDir, "kde_plot.html")
    drReportAssets.write_plotly_figure(create_kde_plot(ccsDf, logTimeUnit),
                                       kdePlotPath, assetsDir)

    ## Per-frame binary pixel maps written by drCollision.get_frame_shadow to <ccsDir>/frames/frame_<frame>.bin
    ## (8-byte header of two little-endian uint32s, width then height, then a packed 1-bit-per-pixel bitmap).
    ## Browsers refuse fetch() of local files when a report is opened from disk, so each .bin gets a
    ## lossless PNG preview next to it. The viewer shows the PNG and links to the .bin; nothing is embedded.
    pixelMapDir = p.join(p.dirname(rawCsv), "frames")
    pixelMaps = []
    for frameIdx in range(len(ccsDf)):
        binPath = p.join(pixelMapDir, f"frame_{int(frameIdx) * (stride or 1)}.bin")
        pngPath = _pixel_map_png(binPath)
        if pngPath is None:
            continue
        pixelMaps.append({
            "token": str(frameIdx),
            "label": p.basename(binPath),
            "image": _rel_href(pngPath, ccsDir),
            "download": _rel_href(binPath, ccsDir),
        })

    ## Per-cluster GIFs (cluster_<n>.gif) are shown when a K-means centroid is hovered.
    clusterDir = p.join(p.dirname(rawCsv), "00_clustered_pdbs")
    for clusterLabel in range(1, _n_clusters(kmeansData) + 1):
        gifPath = p.join(clusterDir, f"cluster_{clusterLabel}.gif")
        if p.isfile(gifPath):
            gifHref = _rel_href(gifPath, ccsDir)
            pixelMaps.append({
                "token": f"cluster_{clusterLabel}",
                "label": f"Cluster {clusterLabel} centroid",
                "image": gifHref,
                "download": gifHref,
            })

    if not pixelMaps:
        drLogger.log_info(
        f"No CCS binary pixel map files found under {pixelMapDir}; "
        "the report's pixel map panel will stay empty until they're generated there.",
        True,
        )

    templateDir = p.dirname(__file__)
    env = Environment(loader=FileSystemLoader(templateDir), autoescape=True)
    template = env.get_template("ccs_report_template.html")
    cssHref = drReportAssets.copy_report_css(ccsDir)
    protein = p.basename(p.dirname(p.normpath(ccsDir)))
    stepName = p.basename(p.normpath(ccsDir))
    context = {
        "cssHref": cssHref,
        "ccs_data": {
            "protein": protein,
            "stepName": stepName,
            "gas": gas,
            "ccsMethod": "ShadowScreen",
            "timeUnit": logTimeUnit,
            "nFrames": len(ccsDf),
            "rawCsv": _rel_href(rawCsv, ccsDir),
            "ccsPlot": _rel_href(ccsPlotPath, ccsDir),
            "kmeansPlot": _rel_href(kmeansPlotPath, ccsDir) if kmeansPlotPath else None,
            "kdePlot": _rel_href(kdePlotPath, ccsDir),
            "pixelMaps": pixelMaps,
        }
    }

    renderedHtml = template.render(context)
    reportPath = p.join(ccsDir, "ccs_report.html")
    with open(reportPath, "w", encoding="utf-8") as reportFile:
        reportFile.write(renderedHtml)

    drLogger.log_info(f"Created CCS report HTML: {reportPath}", True)
    return reportPath


def _rel_href(path: str, fromDir: str) -> str:
    """Relative URL from fromDir to path, always with forward slashes."""
    return p.relpath(path, fromDir).replace(os.sep, "/")


def _n_clusters(kmeansData) -> int:
    """Number of K-means clusters, or 0 if kmeansData is missing or unexpected."""
    try:
        if getattr(kmeansData, "n_clusters", None) is not None:
            return int(kmeansData.n_clusters)
        if getattr(kmeansData, "labels_", None) is not None:
            return len(set(kmeansData.labels_))
    except (TypeError, ValueError):
        pass
    return 0


def _pixel_map_png(binPath: str) -> Optional[str]:
    """
    Convert a binary pixel map (.bin) into a PNG preview beside it (lossless, 1 bit per pixel).

    Returns:
        str | None: The PNG path, or None if the .bin is missing or malformed
    """
    if not p.isfile(binPath):
        return None
    pngPath = p.splitext(binPath)[0] + ".png"
    if p.isfile(pngPath) and p.getmtime(pngPath) >= p.getmtime(binPath):
        return pngPath
    with open(binPath, "rb") as binFile:
        payload = binFile.read()
    if len(payload) < 8:
        return None
    width = int.from_bytes(payload[0:4], "little")
    height = int.from_bytes(payload[4:8], "little")
    nPixels = width * height
    if nPixels == 0 or len(payload) - 8 < (nPixels + 7) // 8:
        return None
    bits = np.unpackbits(np.frombuffer(payload, dtype=np.uint8, offset=8))[:nPixels]
    Image.fromarray((bits.reshape(height, width) * 255).astype(np.uint8), mode="L").convert("1").save(pngPath, optimize=True)
    return pngPath
