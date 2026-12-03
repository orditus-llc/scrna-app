// Explore Results with several samples: the UMAP split into one small panel per sample (or per
// condition), side by side, colored by the current "Color cells by" choice (multiple samples step 4,
// analyst 2026-11-30). Every panel shows all cells in faint grey behind that panel's own cells, so
// each sample is seen against the whole map. Drawn as ONE chart with panels: browsers allow only
// about 16 WebGL charts at once, and a project can have up to 20 samples.
import type { Annotation, Data, Layout } from "plotly.js-dist-min";
import { useMemo } from "react";

import { PlotlyChart } from "./PlotlyChart";

/** How cells are colored: by group (a color per group) or by a value (a color scale). */
export type Coloring =
  | { kind: "groups"; cellGroup: string[]; colors: Record<string, string>; order: string[]; title: string }
  | { kind: "values"; values: (number | null)[]; greyZeros: boolean; title: string; colorTitle: string };

const BACKGROUND = "#c4c4c9"; // all cells, behind each panel's own
const NOT_EXPRESSED = "#d4d4d8";
const TEAL_SCALE: [number, string][] = [
  [0, "#ccfbf1"],
  [0.35, "#2dd4bf"],
  [0.7, "#0d9488"],
  [1, "#134e4a"],
];
const PANEL_HEIGHT = 250;
const MAX_COLUMNS = 4;

export function SplitUmap({
  panels,
  umap,
  barcodes,
  coloring,
  splitLabel,
}: {
  panels: { name: string; cells: number[] }[]; // the cells (indices) of each panel, in panel order
  umap: { x: (number | null)[]; y: (number | null)[] };
  barcodes: string[];
  coloring: Coloring;
  splitLabel: string; // "sample" or "condition"
}) {
  const columns = Math.min(MAX_COLUMNS, Math.ceil(Math.sqrt(panels.length)));
  const rows = Math.ceil(panels.length / columns);

  const chart = useMemo(() => {
    const data: Data[] = [];
    const annotations: Partial<Annotation>[] = [];
    const layout: Partial<Layout> = { showlegend: false, margin: { l: 8, r: 8, t: 24, b: 8 }, hovermode: "closest" };
    const gap = 0.04;
    const width = (1 - gap * (columns - 1)) / columns;
    const height = (1 - gap * (rows - 1)) / rows;
    const values = coloring.kind === "values" ? coloring.values : null;
    const greyZeros = coloring.kind === "values" && coloring.greyZeros;
    const range = values
      ? (() => {
          const v = values.filter((x): x is number => x !== null && (!greyZeros || x !== 0));
          return { min: v.length ? Math.min(...v) : 0, max: v.length ? Math.max(...v) : 1 };
        })()
      : null;
    const allX = umap.x, allY = umap.y;

    panels.forEach((panel, p) => {
      const col = p % columns, row = Math.floor(p / columns);
      const suffix = p === 0 ? "" : String(p + 1);
      const xa = `x${suffix}`, ya = `y${suffix}`;
      const x0 = col * (width + gap), y1 = 1 - row * (height + gap);
      (layout as Record<string, unknown>)[`xaxis${suffix}`] = {
        domain: [x0, x0 + width], showticklabels: false, showgrid: false, zeroline: false, showline: false,
      };
      (layout as Record<string, unknown>)[`yaxis${suffix}`] = {
        domain: [y1 - height, y1], showticklabels: false, showgrid: false, zeroline: false, showline: false,
        scaleanchor: xa,
      };
      annotations.push({
        text: `<b>${panel.name}</b> · ${panel.cells.length.toLocaleString("en-US")} cells`,
        xref: "paper", yref: "paper", x: x0, y: y1, xanchor: "left", yanchor: "bottom", showarrow: false,
        font: { size: 12, color: "#111111" },
      });
      // All cells, faint, behind (no hover).
      data.push({
        type: "scattergl", mode: "markers", xaxis: xa, yaxis: ya, x: allX, y: allY, hoverinfo: "skip",
        marker: { size: 2.5, color: BACKGROUND, opacity: 0.5 },
      } as Data);
      if (coloring.kind === "groups") {
        data.push({
          type: "scattergl", mode: "markers", xaxis: xa, yaxis: ya,
          x: panel.cells.map((i) => allX[i]), y: panel.cells.map((i) => allY[i]),
          customdata: panel.cells.map((i) => [barcodes[i], coloring.cellGroup[i]]),
          marker: { size: 3, color: panel.cells.map((i) => coloring.colors[coloring.cellGroup[i]] ?? "#a1a1aa") },
          hovertemplate: `<b>%{customdata[0]}</b><br>${panel.name}<br>%{customdata[1]}<extra></extra>`,
        } as Data);
      } else {
        const zero = coloring.greyZeros ? panel.cells.filter((i) => !values![i]) : [];
        const shown = (coloring.greyZeros ? panel.cells.filter((i) => values![i]) : panel.cells)
          .slice()
          .sort((a, b) => (values![a] ?? 0) - (values![b] ?? 0));
        if (zero.length)
          data.push({
            type: "scattergl", mode: "markers", xaxis: xa, yaxis: ya,
            x: zero.map((i) => allX[i]), y: zero.map((i) => allY[i]), hoverinfo: "skip",
            marker: { size: 3, color: NOT_EXPRESSED },
          } as Data);
        data.push({
          type: "scattergl", mode: "markers", xaxis: xa, yaxis: ya,
          x: shown.map((i) => allX[i]), y: shown.map((i) => allY[i]),
          customdata: shown.map((i) => [barcodes[i], values![i] ?? 0]),
          marker: {
            size: 3, color: shown.map((i) => values![i] ?? 0), colorscale: TEAL_SCALE,
            cmin: range!.min, cmax: range!.max, showscale: p === 0,
            colorbar: { title: { text: coloring.colorTitle, side: "right" }, thickness: 10, outlinewidth: 0, len: 0.5 },
          },
          hovertemplate: `<b>%{customdata[0]}</b><br>${panel.name}<br>${coloring.title}: %{customdata[1]:.2f}<extra></extra>`,
        } as Data);
      }
    });
    layout.annotations = annotations;
    // The saved image gets a key of the groups (invisible one-point traces named after each group).
    const legend: Data[] =
      coloring.kind === "groups"
        ? coloring.order.map(
            (g) => ({ type: "scatter", mode: "markers", x: [null], y: [null], name: g, showlegend: true,
                      marker: { size: 9, color: coloring.colors[g] } }) as Data,
          )
        : [];
    return { data, layout, exportData: [...data.map((d) => ({ ...d, showlegend: false }) as Data), ...legend] };
  }, [panels, umap, barcodes, coloring, columns, rows]);

  return (
    <div className="flex flex-col gap-3">
      <PlotlyChart
        data={chart.data}
        layout={chart.layout}
        height={rows * PANEL_HEIGHT + 30}
        label={`UMAP split by ${splitLabel}, one panel each, colored by ${coloring.title.toLowerCase()}`}
        download={{
          name: `UMAP by ${splitLabel} ${coloring.title}`,
          title: `${coloring.title}, one panel per ${splitLabel}`,
          legend: coloring.kind === "groups",
          data: chart.exportData,
        }}
      />
      {coloring.kind === "groups" && (
        <ul aria-label={coloring.title} className="m-0 flex list-none flex-wrap gap-x-4 gap-y-1 p-0 text-[13px]">
          {coloring.order.map((g) => (
            <li key={g} className="flex items-center gap-[6px]">
              <span aria-hidden="true" className="inline-block size-[10px] rounded-full" style={{ background: coloring.colors[g] }} />
              {g}
            </li>
          ))}
        </ul>
      )}
    </div>
  );
}
