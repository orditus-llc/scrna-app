// Unit tests for the file check before uploading (run with `npm test`).
import { describe, expect, it } from "vitest";

import { sampleNameFromFile } from "../components/Samples";
import { acceptedEnding, fileProblem } from "./shinyUpload";

describe("acceptedEnding", () => {
  it("accepts .h5ad, 10x .h5 and text tables (also .gz), in any letter case", () => {
    expect(acceptedEnding("sample.h5ad")).toBe(".h5ad");
    expect(acceptedEnding("filtered_feature_bc_matrix.h5")).toBe(".h5");
    expect(acceptedEnding("SAMPLE.H5AD")).toBe(".h5ad");
    expect(acceptedEnding("counts.csv")).toBe(".csv");
    expect(acceptedEnding("counts.TSV.GZ")).toBe(".tsv.gz");
  });

  it("rejects other files", () => {
    expect(acceptedEnding("matrix.mtx.gz")).toBeNull();
    expect(acceptedEnding("sample.h5ad.gz")).toBeNull();
  });
});

describe("fileProblem", () => {
  it("explains reads and annotations, before uploading", () => {
    expect(fileProblem("R1.fastq.gz")).toContain("raw sequencing reads (FASTQ)");
    expect(fileProblem("possorted.bam")).toContain("aligned sequencing reads (BAM)");
    expect(fileProblem("genes.gtf")).toContain("gene annotation (GTF)");
    expect(fileProblem("genes.gff3.gz")).toContain("gene annotation (GFF3)");
    expect(fileProblem("matrix.mtx.gz")).toContain("Upload the whole folder");
  });

  it("accepts a matrix folder as one archive", () => {
    expect(fileProblem("filtered_feature_bc_matrix.zip")).toBeNull();
    expect(fileProblem("sample.tar.gz")).toBeNull();
    expect(acceptedEnding("sample.TGZ")).toBe(".tgz");
    expect(fileProblem("velocyto.loom")).toBeNull();
    expect(fileProblem("multiome.h5mu")).toBeNull();
    expect(fileProblem("seurat_object.rds")).toBeNull();
    expect(fileProblem("workspace.RData")).toBeNull();
  });

  it("says nothing for readable files and names the formats otherwise", () => {
    expect(fileProblem("counts.csv.gz")).toBeNull();
    expect(fileProblem("data.xlsx")).toContain("isn't a supported format");
  });
});

describe("sampleNameFromFile", () => {
  it("drops the format ending", () => {
    expect(sampleNameFromFile("donor_1.csv.gz")).toBe("donor_1");
    expect(sampleNameFromFile("donor_2.h5ad")).toBe("donor_2");
    expect(sampleNameFromFile("donor_3.tar.gz")).toBe("donor_3");
    expect(sampleNameFromFile("donor_4.zip")).toBe("donor_4");
    expect(sampleNameFromFile("donor_5.h5mu")).toBe("donor_5");
    expect(sampleNameFromFile("donor_6.loom")).toBe("donor_6");
    expect(sampleNameFromFile("donor_7.RData")).toBe("donor_7");
  });
});
