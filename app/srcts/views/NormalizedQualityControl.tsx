// Quality Control when the file holds already-normalized values (the answer to "What's in the file?" on
// Data Overview). Nothing is filtered or suggested: total counts and % mitochondrial lose their meaning
// after normalization, so only genes per cell (still exact) is shown, for information (analyst,
// 2026-11-25). The two Quality Control steps run by themselves when the answer is confirmed.
import type { Data } from "plotly.js-dist-min";
import { useMemo } from "react";

import { InfoBox } from "../components/fields";
import { InfoTip } from "../components/InfoTip";
import { PlotlyChart } from "../components/PlotlyChart";
import { StepHeader, SummaryStrip } from "../components/StepPage";
import { goTo, type Page } from "../navigation";
import type { NormalizedQcPayload, Step } from "../types";
import { ActionBar } from "./stepShared";

const INK = "#111111";
const fmt = (n: number) => n.toLocaleString("en-US", { maximumFractionDigits: 0 });

export function NormalizedQualityControl({
  qc,
  step,
  onNavigate,
}: {
  qc: NormalizedQcPayload;
  step: Step | undefined;
  onNavigate: (page: Page) => void;
}) {
  const genes = qc.genes;
  const violins = useMemo(() => {
    if (!genes) return [];
    const samples = genes.samples.length > 1 ? genes.samples : [null];
    return samples.map((sample, s) => {
      const keep = genes.n_genes.map((_, i) => sample === null || genes.sample?.[i] === s);
      return {
        type: "violin",
        y: genes.n_genes.filter((_, i) => keep[i]),
        name: sample ?? "All cells",
        points: genes.n_genes.length > 20000 ? false : "all",
        jitter: 0.45,
        pointpos: 0,
        marker: { size: 2.5, color: INK, opacity: 0.35 },
        line: { color: "#52525b", width: 1 },
        fillcolor: "rgba(17,17,17,0.06)",
        box: { visible: true, width: 0.12 },
        hoveron: "points",
        hovertemplate: `${sample ? `${sample}<br>` : ""}Genes per cell %{y:,}<extra></extra>`,
      } as Data;
    });
  }, [genes]);

  return (
    <div className="flex flex-col gap-6 px-8 pt-[30px] pb-10">
      <StepHeader step={step} />
      <InfoBox label="Quality Control skipped" className="flex flex-col gap-1 text-[14px]">
        <span className="font-bold text-ink">
          Skipped: your file holds {qc.values_text.toLowerCase()}, so no cells or genes are filtered.{" "}
          <InfoTip label="Why Quality Control is skipped">
            The usual limits use each cell's total counts and % mitochondrial, which change meaning once values are
            normalized. Genes per cell stays exact, so it's shown here for information. Filter low-quality cells before
            normalizing, or upload the raw counts to use Quality Control.
          </InfoTip>
        </span>
        <span className="text-[13px] text-muted">Change what's in the file on Data Overview.</span>
      </InfoBox>

      {genes ? (
        <>
          <SummaryStrip
            items={[
              { label: "Cells", value: fmt(genes.n_cells), note: "all kept" },
              { label: "Genes", value: fmt(genes.n_genes_total), note: "all kept" },
              {
                label: "Median genes per cell",
                value: fmt(genes.median),
                note:
                  genes.samples.length > 1
                    ? `per sample ${fmt(Math.min(...Object.values(genes.median_by_sample)))}–${fmt(Math.max(...Object.values(genes.median_by_sample)))}`
                    : "for information",
              },
            ]}
          />
          <section aria-label="Genes per cell" className="flex flex-col gap-2">
            <h2 className="m-0 border-b border-field pb-[10px] text-[16px] font-bold">Genes per cell</h2>
            <PlotlyChart
              data={violins}
              height={340}
              label="Violin plot of genes per cell for every cell"
              download={{ name: "Quality Control genes per cell", title: "Genes per cell, every cell (normalized values)" }}
              layout={{
                xaxis: { visible: genes.samples.length > 1, automargin: true },
                yaxis: { title: { text: "Genes per cell" }, gridcolor: "#ececef" },
                showlegend: false,
                margin: { l: 64, r: 16, t: 16, b: genes.samples.length > 1 ? 90 : 24 },
              }}
            />
          </section>
        </>
      ) : (
        <p className="m-0 text-[14px] text-muted">Genes per cell appears here once your data is confirmed on Data Overview.</p>
      )}

      <ActionBar
        label="Quality Control"
        status={
          step?.confirmation ? (
            <span className="text-body">{step.confirmation}</span>
          ) : (
            <span className="font-bold text-accent-text">{step?.prerequisite_text ?? "Confirm your data on Data Overview first."}</span>
          )
        }
        upToDate={step?.status === "done"}
        nextTitle="Preprocessing"
        onContinue={() => goTo(onNavigate, "preprocessing")}
      />
    </div>
  );
}
