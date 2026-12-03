// Send a file to the server with Shiny's own upload system (the one behind Shiny's standard
// file button), so Shiny stores it in the session's upload folder and deletes it when the
// session ends. Three parts, as in Shiny's file input:
//   1. "uploadInit": tell the server the file's name, size and type; it answers with an
//      upload address,
//   2. POST the file's bytes to that address (progress is reported as it goes),
//   3. "uploadEnd": the server sets the input `inputId` to [{name, size, type, datapath}, …].
// shinyreact has no upload component, so this uses Shiny's in-page API (window.Shiny.shinyapp),
// which Shiny's own file button uses too. A browser check covers it.

interface ShinyApp {
  makeRequest(
    method: string,
    args: unknown[],
    onSuccess: (value: unknown) => void,
    onError: (message: string) => void,
    blobs: undefined,
  ): void;
}

declare global {
  interface Window {
    Shiny?: { shinyapp?: ShinyApp };
  }
}

function request<T>(method: string, args: unknown[]): Promise<T> {
  const app = window.Shiny?.shinyapp;
  if (!app) return Promise.reject(new Error("Not connected to the analysis server."));
  return new Promise((resolve, reject) =>
    app.makeRequest(method, args, (value: unknown) => resolve(value as T), (message: string) => reject(new Error(message)), undefined),
  );
}

/** Upload `file` to the server as the value of input `inputId`. `onProgress` gets 0–1. */
export async function uploadToShiny(file: File, inputId: string, onProgress: (fraction: number) => void): Promise<void> {
  await uploadFilesToShiny([file], inputId, onProgress);
}

/** Upload several files as one value of input `inputId` (a list, in this order), as Shiny's file
 * button does with "multiple": announce them all, send them one after another to the same address,
 * then finish. `onProgress` gets 0–1 over all the files' bytes. */
export async function uploadFilesToShiny(files: File[], inputId: string, onProgress: (fraction: number) => void): Promise<void> {
  const { jobId, uploadUrl } = await request<{ jobId: string; uploadUrl: string }>("uploadInit", [
    files.map((file) => ({ name: file.name, size: file.size, type: file.type })),
  ]);
  const total = files.reduce((sum, file) => sum + file.size, 0) || 1;
  let sent = 0;
  for (const file of files) {
    await new Promise<void>((resolve, reject) => {
      const xhr = new XMLHttpRequest();
      xhr.open("POST", uploadUrl);
      xhr.setRequestHeader("Content-Type", "application/octet-stream");
      xhr.upload.onprogress = (e) => e.lengthComputable && onProgress((sent + e.loaded) / total);
      xhr.onload = () => (xhr.status >= 200 && xhr.status < 300 ? resolve() : reject(new Error(`Upload failed (${xhr.status}).`)));
      xhr.onerror = () => reject(new Error("Upload failed: the connection was interrupted."));
      xhr.send(file);
    });
    sent += file.size;
  }
  onProgress(1);
  await request("uploadEnd", [jobId, inputId]);
}

/** File endings the app accepts (app/payloads.py and scrna_analysis/load_data.py FORMATS). */
// Formats the app reads (text tables may also be .gz-compressed). Keep in step with
// scrna_analysis/load_data.py FORMATS.
export const ACCEPTED_FILES = [
  ".h5ad", ".h5", ".csv", ".tsv", ".txt", ".csv.gz", ".tsv.gz", ".txt.gz", ".loom", ".h5mu",
  ".rds", ".rda", ".rdata", // Seurat / SingleCellExperiment objects saved from R
  // One archive: a Matrix Market folder (e.g. 10x's filtered_feature_bc_matrix) or an AnnData Zarr store
  ".zip", ".tar.gz", ".tgz", ".tar",
];

// Files that aren't count matrices: explained here, before uploading (FASTQ and BAM files can be very
// large). Same wording as scrna_analysis/load_data.py NOT_COUNT_MATRICES.
const ALIGN =
  "Reads must first be aligned to a genome and counted per gene and cell, for example with Cell Ranger, STARsolo, " +
  "alevin-fry or kallisto | bustools. Then upload their output: the filtered matrix (.h5) or a table of counts.";
const ANNOTATION = (kind: string) =>
  `is a gene annotation (${kind}): it tells alignment tools where genes are, and holds no cells. Upload the count ` +
  "matrix made with it instead.";
export const NOT_COUNT_MATRICES: Record<string, string> = {
  ".fastq": `holds raw sequencing reads (FASTQ), not a count matrix. ${ALIGN}`,
  ".fq": `holds raw sequencing reads (FASTQ), not a count matrix. ${ALIGN}`,
  ".bam": `holds aligned sequencing reads (BAM), not a count matrix. ${ALIGN}`,
  ".sam": `holds aligned sequencing reads (SAM), not a count matrix. ${ALIGN}`,
  ".cram": `holds aligned sequencing reads (CRAM), not a count matrix. ${ALIGN}`,
  ".gtf": ANNOTATION("GTF"),
  ".gff": ANNOTATION("GFF"),
  ".gff3": ANNOTATION("GFF3"),
  ".mtx":
    "is a Matrix Market file on its own; its cell and gene names are in separate files. Upload the whole folder " +
    "(matrix, barcodes and features or genes) as one .zip or .tar.gz.",
  ".mm":
    "is a Matrix Market file on its own; its cell and gene names are in separate files. Upload the whole folder " +
    "(matrix and its two name files) as one .zip or .tar.gz.",
};
// What the file picker offers: the formats read plus the ones explained (so choosing one shows why).
export const PICKABLE_FILES = [...ACCEPTED_FILES, ".RData", ".gz", ...Object.keys(NOT_COUNT_MATRICES)];

/** A file name's ending, if accepted; otherwise null. */
export function acceptedEnding(name: string): string | null {
  const lower = name.toLowerCase();
  return ACCEPTED_FILES.find((ending) => lower.endsWith(ending)) ?? null;
}

/** Why a file can't be used: a read or annotation file explained, or an unsupported format. */
export function fileProblem(name: string): string | null {
  if (acceptedEnding(name)) return null;
  const lower = name.toLowerCase().replace(/\.gz$/, "");
  const ending = Object.keys(NOT_COUNT_MATRICES).find((e) => lower.endsWith(e));
  if (ending) return `'${name}' ${NOT_COUNT_MATRICES[ending]}`;
  return `'${name}' isn't a supported format. Use an AnnData (.h5ad) file, a 10x Genomics (.h5) file, a text table (.csv, .tsv or .txt, optionally .gz), Loom (.loom), MuData (.h5mu), a Seurat or SingleCellExperiment object (.rds, .RData), or a matrix folder or Zarr store as one .zip or .tar.gz.`;
}
