// Data Overview's "Confirm your data": what's in the file (raw counts or normalized values), the
// species and tissue of the sample (and an optional description). Required before the analysis continues, because they decide which cell types Cell
// Type Annotation compares. The demo's arrive confirmed from its metadata; uploads start empty,
// with the species suggested from how the mitochondrial genes are named. The tissue is one of
// CELLxGENE Census's tissues; those with a Census marker reference come first.
import { useShinyInput } from "@posit-dev/shinyreact";
import { Check } from "lucide-react";
import { useEffect, useRef, useState } from "react";

import {
  clickCount,
  type CensusTissue,
  type Click,
  type MetadataInfo,
  type SamplesTableInfo,
  type TableInfo,
  type ValueSource,
  type ValuesAnswer,
  type ValuesInfo,
} from "../types";
import { InfoBox } from "./fields";
import { InfoTip } from "./InfoTip";
import { Button } from "./ui/button";

interface MetadataSend {
  species: string;
  tissue: string | null; // the Census tissue
  about: string;
  stage: string | null; // "adult", "developing" or null (not given)
  values: ValuesAnswer; // what's in the file
  where: string | null; // which matrix
  logged: boolean | null; // normalized values: already log-transformed? (only when the numbers can't tell)
  genes_in: "rows" | "columns" | Record<string, "rows" | "columns"> | null; // text tables: where the genes are (several samples: per sample)
}

/** The matrix to use for an answer: the suggested one if it fits, else the fitting one with most genes. */
function matrixFor(v: ValuesInfo, answer: ValuesAnswer): string | null {
  const fits = v.sources.filter((s) => (answer === "raw" ? s.gives_raw_counts : s.usable));
  const suggested = fits.find((s) => s.where === v.suggested);
  if (suggested && (answer === "raw" || !suggested.gives_raw_counts)) return suggested.where;
  const preferred = answer === "normalized" ? fits.filter((s) => !s.gives_raw_counts) : fits;
  const pool = preferred.length > 0 ? preferred : fits;
  return pool.reduce<ValueSource | null>((best, s) => (best === null || s.n_genes > best.n_genes ? s : best), null)
    ?.where ?? null;
}

export function ConfirmMetadata({ meta }: { meta: MetadataInfo }) {
  const [click, setClick] = useShinyInput<Click<MetadataSend>>("confirm_metadata", 0);
  const [editing, setEditing] = useState(!meta.confirmed);
  const [species, setSpecies] = useState(meta.species ?? meta.suggested_species ?? "");
  const [tissue, setTissue] = useState(meta.tissue ?? "");
  const [about, setAbout] = useState(meta.about ?? "");
  const [stage, setStage] = useState(meta.stage ?? "");
  const v = meta.values;
  const [answer, setAnswer] = useState<ValuesAnswer>(v?.current?.values ?? v?.suggested_values ?? "raw");
  const [where, setWhere] = useState<string | null>(v?.current?.where ?? v?.suggested ?? null);
  const [logged, setLogged] = useState<boolean | null>(v?.current?.logged ?? null);
  // Text tables: where the genes are. One answer for a single file; per sample for several (only the unclear
  // ones need an answer; the others start at what their names show).
  const single = meta.table && !("by_sample" in meta.table) ? meta.table : null;
  const perSample = meta.table && "by_sample" in meta.table ? meta.table : null;
  const startLayouts = () =>
    Object.fromEntries((perSample?.by_sample ?? []).map((t) => [t.sample, t.confirmed ?? t.detected ?? null]));
  const [genesIn, setGenesIn] = useState<"rows" | "columns" | null>(single?.confirmed ?? single?.detected ?? null);
  const [layouts, setLayouts] = useState<Record<string, "rows" | "columns" | null>>(startLayouts);
  const sent = useRef(false);

  // The server has accepted the confirmation when the metadata changes: close the form.
  useEffect(() => {
    if (sent.current) {
      sent.current = false;
      setEditing(false);
    }
  }, [meta.text, meta.about, meta.confirmed_by]);

  const needsTissue = meta.marker_species.includes(species);
  const censusTissues = meta.census_tissues[species] ?? [];
  const source = v?.sources.find((s) => s.where === where) ?? null;
  const needsLogged = answer === "normalized" && source !== null && source.logged === null;
  const valuesReady = source !== null && (!needsLogged || logged !== null);
  const layoutReady = single ? genesIn !== null : perSample ? Object.values(layouts).every((v) => v !== null) : true;
  const ready = species !== "" && (!needsTissue || tissue !== "") && valuesReady && layoutReady;

  const startEditing = () => {
    setSpecies(meta.species ?? meta.suggested_species ?? "");
    setTissue(meta.tissue ?? "");
    setAbout(meta.about ?? "");
    setStage(meta.stage ?? "");
    setAnswer(v?.current?.values ?? v?.suggested_values ?? "raw");
    setWhere(v?.current?.where ?? v?.suggested ?? null);
    setLogged(v?.current?.logged ?? null);
    setGenesIn(single?.confirmed ?? single?.detected ?? null);
    setLayouts(startLayouts());
    setEditing(true);
  };
  const confirm = () => {
    sent.current = true;
    setClick({
      n: clickCount(click) + 1,
      settings: {
        species,
        tissue: needsTissue ? tissue : null,
        about,
        stage: stage || null,
        values: answer,
        where,
        logged: needsLogged ? logged : null,
        genes_in: single ? genesIn : perSample ? (layouts as Record<string, "rows" | "columns">) : null,
      },
    });
  };

  return (
    <section aria-label="Confirm your data" className="flex flex-col gap-3">
      <h2 className="m-0 border-b border-field pb-[10px] text-[16px] font-bold">Confirm your data</h2>

      {!editing && meta.confirmed ? (
        <InfoBox label="Confirmed species and tissue" className="flex flex-wrap items-start gap-x-4 gap-y-2 text-[14px]">
          <span className="flex min-w-0 flex-[1_1_360px] flex-col gap-[3px]">
            <span className="flex items-center gap-2 font-bold text-ink">
              <Check aria-hidden="true" size={16} strokeWidth={3} className="text-ok" /> {meta.text}
              {v?.text ? ` · ${v.text}` : ""}
            </span>
            <span className="text-[13px] text-muted">
              {meta.confirmed_by === "dataset" ? "From the dataset's metadata." : "Confirmed by you."}
              {meta.about ? ` ${meta.about}` : ""}
            </span>
          </span>
          {/* Species and tissue supplied with the dataset (e.g. the demo) are fixed. */}
          {meta.confirmed_by !== "dataset" && (
            <Button variant="secondary" size="small" onClick={startEditing}>
              Edit
            </Button>
          )}
        </InfoBox>
      ) : (
        <div className="flex max-w-[760px] flex-col gap-4">
          <p className="m-0 text-[14px] text-body">
            Fields marked <Required /> are required before the analysis can continue.
          </p>

          {single && <LayoutField table={single} genesIn={genesIn} onChange={setGenesIn} />}
          {perSample && (
            <SamplesLayoutField
              tables={perSample}
              layouts={layouts}
              onChange={(sample, g) => setLayouts({ ...layouts, [sample]: g })}
            />
          )}

          {v && (
            <ValuesField
              info={v}
              answer={answer}
              where={where}
              logged={logged}
              onAnswer={(next) => {
                setAnswer(next);
                setWhere(matrixFor(v, next));
                setLogged(null);
              }}
              onWhere={(next) => {
                setWhere(next);
                setLogged(null);
              }}
              onLogged={setLogged}
            />
          )}

          <div className="flex max-w-[420px] flex-col gap-[6px]">
            <span className="text-[14px] leading-snug">
              <label htmlFor="meta_species" className="font-bold">
                Species <Required />
              </label>{" "}
              <InfoTip label="About Species">
                The species your cells come from. Cell types can be predicted for human and mouse; other species run every
                other step.
              </InfoTip>
            </span>
            {meta.suggestion_reason && (
              <span className="text-[13px] text-muted">
                Suggested from the gene names: {meta.suggestion_reason}{meta.suggestion_reason.endsWith("…") ? "" : "."}{" "}
                <InfoTip label="About the suggestion">
                  Read from how the genes are named (Ensembl ID prefix, how symbols are written, mitochondrial genes),
                  not from their expression. Data renamed to another species' genes would not be noticed.
                </InfoTip>
              </span>
            )}
            <select
              id="meta_species"
              value={species}
              aria-required="true"
              onChange={(e) => {
                const next = e.target.value;
                setSpecies(next);
                setTissue("");
              }}
              className="rounded-none border border-field bg-white px-[10px] py-2 text-[14px]"
            >
              <option value="">Choose a species</option>
              {meta.species_options.map((o) => (
                <option key={o.value} value={o.value}>
                  {o.label}
                </option>
              ))}
            </select>
          </div>

          <fieldset className="m-0 flex flex-col gap-2 border-0 p-0">
            <legend className="float-left w-full p-0 text-[14px] leading-snug">
              <span className="font-bold">
                Tissue {needsTissue && <Required />}
              </span>{" "}
              <InfoTip label="About Tissue">
                Where your cells come from. Cell types are compared with CELLxGENE Census reference cells from this tissue,
                and CellTypist gives a second opinion where it has a model.
              </InfoTip>
            </legend>
            {species === "" ? (
              <span className="text-[13px] text-muted">Choose a species to see its tissues.</span>
            ) : !needsTissue ? (
              <span className="text-[13px] text-muted">
                Not needed: there are no cell-type references for this species, so Cell Type Annotation will be left out.
                Every other step works.
              </span>
            ) : censusTissues.length > 0 ? (
              <>
                <CensusTissuePicker options={censusTissues} tissue={tissue} onChoose={setTissue} />
                {meta.tissues_found && (
                  <span className="text-[13px] font-bold text-accent-text">
                    Your cells come from {meta.tissues_found.tissues.length} tissues (column “{meta.tissues_found.column}”:{" "}
                    {meta.tissues_found.tissues.map((t) => `${t.tissue} ${t.n_cells.toLocaleString("en-US")}`).join(", ")}{" "}
                    cells). Analyze each tissue as a separate project.{" "}
                    <InfoTip label="Why one tissue per project">
                      Cell types are compared with reference cells from one tissue, so cells from another tissue would be
                      matched against the wrong cell types.
                    </InfoTip>
                  </span>
                )}
              </>
            ) : (
              <span className="text-[13px] font-bold text-accent-text">
                The list of tissues isn't available on this installation, so the tissue can't be chosen yet.
              </span>
            )}
          </fieldset>

          <div className="flex max-w-[560px] flex-col gap-[6px]">
            <span className="flex items-center gap-1">
              <label htmlFor="meta_stage" className="text-[14px] font-bold">
                Stage <span className="font-normal text-muted">(optional)</span>
              </label>
              <InfoTip label="About Stage">
                Whether the sample comes from an adult or from an embryo or fetus. Used to suggest a matching CellTypist
                model, for example the developing mouse brain model for embryonic brain.
              </InfoTip>
            </span>
            <select
              id="meta_stage"
              value={stage}
              onChange={(e) => setStage(e.target.value)}
              className="max-w-[320px] rounded-none border border-field bg-white px-[10px] py-2 text-[14px]"
            >
              <option value="">Not specified</option>
              {meta.stage_options.map((o) => (
                <option key={o.value} value={o.value}>
                  {o.label}
                </option>
              ))}
            </select>
          </div>

          <div className="flex max-w-[560px] flex-col gap-[6px]">
            <label htmlFor="meta_about" className="text-[14px] font-bold">
              About this sample <span className="font-normal text-muted">(optional)</span>
            </label>
            <textarea
              id="meta_about"
              value={about}
              maxLength={meta.max_about_length}
              rows={2}
              placeholder="e.g. healthy donor, fresh tissue"
              onChange={(e) => setAbout(e.target.value)}
              className="rounded-none border border-field bg-white px-[10px] py-2 text-[14px]"
            />
            <span className="text-[12px] text-muted">Shown in the run report; not used in the analysis.</span>
          </div>

          <div className="flex flex-wrap items-center gap-3">
            <Button disabled={!ready} onClick={confirm}>
              Confirm your data
            </Button>
            {meta.confirmed && (
              <Button variant="secondary" onClick={() => setEditing(false)}>
                Cancel
              </Button>
            )}
            {!ready && (
              <span className="text-[13px] text-muted">
                {!layoutReady
                  ? perSample
                    ? "Say whether genes are in the rows or the columns of each table."
                    : "Say whether genes are in the rows or the columns."
                  : !valuesReady
                  ? source === null
                    ? "Choose what's in the file."
                    : "Say whether the values are already log-transformed."
                  : species === ""
                    ? "Choose the species."
                    : "Choose the tissue."}
              </span>
            )}
          </div>
        </div>
      )}

      {meta.mismatch && (
        <p className="m-0 text-[14px] font-bold text-accent-text" role="status">
          ▲ {meta.mismatch}
        </p>
      )}
    </section>
  );
}

/** Text tables: whether genes are in the rows or the columns. Pre-selected when the names show it;
 * otherwise the user must say (analyst, 2026-11-29). A different answer reads the table again. */
function LayoutField({
  table,
  genesIn,
  onChange,
}: {
  table: TableInfo;
  genesIn: "rows" | "columns" | null;
  onChange: (genesIn: "rows" | "columns") => void;
}) {
  return (
    <fieldset className="m-0 flex flex-col gap-2 border-0 p-0">
      <legend className="float-left w-full p-0 text-[14px] leading-snug">
        <span className="font-bold">
          Genes are in <Required />
        </span>{" "}
        <InfoTip label="About the table's layout">
          A count table or Matrix Market file has one row per gene and one column per cell, or the other way round. A
          table's first column holds the row names and its first line the column names.
        </InfoTip>
      </legend>
      <div className="flex flex-wrap gap-x-6 gap-y-1 text-[14px]" role="radiogroup">
        {(["rows", "columns"] as const).map((g) => (
          <label key={g} className="flex items-center gap-2">
            <input type="radio" name="meta_genes_in" checked={genesIn === g} onChange={() => onChange(g)} className="accent-ink" />
            {g === "rows" ? "Rows (one column per cell)" : "Columns (one row per cell)"}
            {table.detected === g && <span className="text-[13px] text-muted">(detected)</span>}
          </label>
        ))}
      </div>
      <span className="text-[13px] text-muted">
        {table.detected ? `Detected because ${table.reason}.` : `Couldn't tell from the names: ${table.reason}. Please say.`}
        {genesIn !== null && genesIn !== table.current && " The table is read again this way when you confirm."}
      </span>
      {table.annotation_columns.length > 0 && (
        <span className="text-[13px] text-muted">
          Text columns kept as annotations, not values: {table.annotation_columns.join(", ")}.
        </span>
      )}
    </fieldset>
  );
}

/** Several samples: where the genes are in each sample's table. Tables whose names show it are
 * pre-selected; the others must be answered (analyst, 2026-11-30: asked per file). */
function SamplesLayoutField({
  tables,
  layouts,
  onChange,
}: {
  tables: SamplesTableInfo;
  layouts: Record<string, "rows" | "columns" | null>;
  onChange: (sample: string, genesIn: "rows" | "columns") => void;
}) {
  return (
    <fieldset className="m-0 flex flex-col gap-2 border-0 p-0">
      <legend className="float-left w-full p-0 text-[14px] leading-snug">
        <span className="font-bold">
          Genes are in <Required />
        </span>{" "}
        <InfoTip label="About the tables' layout">
          Each table has one row per gene and one column per cell, or the other way round. Tables whose names show it are
          filled in; say it for the others.
        </InfoTip>
      </legend>
      <table className="max-w-[640px] border-collapse text-[14px]">
        <tbody>
          {tables.by_sample.map((t) => (
            <tr key={t.sample} className="border-b border-line">
              <th scope="row" className="py-[6px] pr-4 text-left font-semibold">
                {t.sample}
              </th>
              {(["rows", "columns"] as const).map((g) => (
                <td key={g} className="py-[6px] pr-4">
                  <label className="flex items-center gap-2">
                    <input
                      type="radio"
                      name={`meta_genes_in_${t.sample}`}
                      checked={layouts[t.sample] === g}
                      onChange={() => onChange(t.sample, g)}
                      className="accent-ink"
                    />
                    {g === "rows" ? "Rows" : "Columns"}
                    {t.detected === g && <span className="text-[13px] text-muted">(detected)</span>}
                  </label>
                </td>
              ))}
              <td className="py-[6px] text-[13px] text-muted">{t.detected ? "" : "Couldn't tell from the names"}</td>
            </tr>
          ))}
        </tbody>
      </table>
    </fieldset>
  );
}

/** "What's in the file?": raw counts or normalized values, which matrix, and (when the numbers
 * can't tell) whether normalized values are already log-transformed. Starts at the suggestion. */
function ValuesField({
  info,
  answer,
  where,
  logged,
  onAnswer,
  onWhere,
  onLogged,
}: {
  info: ValuesInfo;
  answer: ValuesAnswer;
  where: string | null;
  logged: boolean | null;
  onAnswer: (answer: ValuesAnswer) => void;
  onWhere: (where: string) => void;
  onLogged: (logged: boolean) => void;
}) {
  const fits = info.sources.filter((s) => (answer === "raw" ? s.gives_raw_counts : s.usable));
  const source = info.sources.find((s) => s.where === where) ?? null;
  const samples = Object.entries(info.kind_by_sample);
  return (
    <fieldset className="m-0 flex flex-col gap-2 border-0 p-0">
      <legend className="float-left w-full p-0 text-[14px] leading-snug">
        <span className="font-bold">
          What's in the file? <Required />
        </span>{" "}
        <InfoTip label="About what's in the file">
          Raw counts run every step. Normalized values skip Quality Control's filtering and the normalization; steps that
          need counts (the gene test in Compare Conditions) are switched off.
        </InfoTip>
      </legend>
      <div className="flex flex-wrap gap-x-6 gap-y-1 text-[14px]" role="radiogroup">
        {(["raw", "normalized"] as const).map((a) => (
          <label key={a} className="flex items-center gap-2">
            <input
              type="radio"
              name="meta_values"
              checked={answer === a}
              onChange={() => onAnswer(a)}
              className="accent-ink"
            />
            {a === "raw" ? "Raw counts" : "Normalized values"}
            {info.suggested_values === a && <span className="text-[13px] text-muted">(suggested)</span>}
          </label>
        ))}
      </div>

      {fits.length === 0 ? (
        <span className="text-[13px] font-bold text-accent-text">
          ▲ No raw counts in this file: its values aren't whole numbers. Choose Normalized values.
        </span>
      ) : (
        <>
          {(fits.length > 1 || where !== "X") && (
            <div className="flex max-w-[420px] flex-col gap-[6px]">
              <label htmlFor="meta_where" className="text-[13px] text-muted">
                Taken from
              </label>
              <select
                id="meta_where"
                value={where ?? ""}
                onChange={(e) => onWhere(e.target.value)}
                className="rounded-none border border-field bg-white px-[10px] py-2 text-[14px]"
              >
                {fits.map((s) => (
                  <option key={s.where} value={s.where}>
                    {s.label} ({s.n_genes.toLocaleString("en-US")} genes)
                  </option>
                ))}
              </select>
            </div>
          )}
          {source && (
            <span className="text-[13px] text-muted">
              Found in {source.label.charAt(0).toLowerCase() + source.label.slice(1)}: {source.detail}.
            </span>
          )}
          {source && answer === "normalized" && source.gives_raw_counts && (
            <span className="text-[13px] font-bold text-accent-text">
              ▲ These values are whole numbers, which looks like raw counts.
            </span>
          )}
          {source && answer === "normalized" && source.logged === null && (
            <div className="flex flex-wrap items-center gap-x-6 gap-y-1 text-[14px]" role="radiogroup">
              <span>
                Already log-transformed? <Required />
              </span>
              {[true, false].map((value) => (
                <label key={String(value)} className="flex items-center gap-2">
                  <input
                    type="radio"
                    name="meta_logged"
                    checked={logged === value}
                    onChange={() => onLogged(value)}
                    className="accent-ink"
                  />
                  {value ? "Yes" : "No"}
                </label>
              ))}
            </div>
          )}
        </>
      )}
      {info.notes.map((note) => (
        <span key={note} className="text-[13px] text-muted">
          {note}
        </span>
      ))}
      {samples.length > 1 && (
        <span className="text-[13px] text-muted">
          Each sample: {samples.map(([name, kind]) => `${name}: ${kind.toLowerCase()}`).join("; ")}.
        </span>
      )}
    </fieldset>
  );
}

/** The red asterisk of a required field. */
function Required() {
  return (
    <span className="font-extrabold text-required" aria-label="required">
      *
    </span>
  );
}

/** One Census tissue: those with a Census marker reference first, then the rest. */
function CensusTissuePicker({
  options,
  tissue,
  onChoose,
}: {
  options: CensusTissue[];
  tissue: string;
  onChoose: (tissue: string) => void;
}) {
  const ready = options.filter((o) => o.has_table);
  const others = options.filter((o) => !o.has_table);
  const chosen = options.find((o) => o.tissue === tissue);
  return (
    <div className="flex flex-col gap-2">
      <select
        id="meta_tissue"
        aria-label="Tissue"
        aria-required="true"
        value={tissue}
        onChange={(e) => onChoose(e.target.value)}
        className="max-w-[420px] rounded-none border border-field bg-white px-[10px] py-2 text-[14px]"
      >
        <option value="">Choose a tissue</option>
        {ready.length > 0 && (
          <optgroup label="Census reference ready">
            {ready.map((o) => (
              <option key={o.tissue} value={o.tissue}>
                {o.label}
              </option>
            ))}
          </optgroup>
        )}
        <optgroup label={ready.length > 0 ? "No Census reference yet" : "Tissues"}>
          {others.map((o) => (
            <option key={o.tissue} value={o.tissue}>
              {o.label}
            </option>
          ))}
        </optgroup>
      </select>
      {chosen && !chosen.has_table && (
        <span className="text-[13px] text-muted">
          No Census reference is built for {chosen.label.toLowerCase()} yet, so Cell Type Annotation won't run the marker
          check.{" "}
          {chosen.celltypist_model
            ? "CellTypist will still give its answer for each cluster."
            : "CellTypist has no model for it either, so you'll review the clusters with their marker genes."}
        </span>
      )}
    </div>
  );
}
