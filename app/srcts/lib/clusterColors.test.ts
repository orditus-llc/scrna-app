// The page's cluster colors against d3's own output (tests/fixtures/colors/d3_rainbow.json, made by
// scripts/make_color_answers.mjs). The Python port used for the exported file (scrna_analysis/colors.py)
// is checked against the same file, so the app and the file always use the same colors.
import { describe, expect, it } from "vitest";

import d3Answers from "../../../tests/fixtures/colors/d3_rainbow.json";
import { clusterColors } from "./clusterColors";

const answers = d3Answers as Record<string, string[]>;

describe("clusterColors", () => {
  it("equals d3's interpolateRainbow at i / n for 1 to 40 groups", () => {
    for (const [n, expected] of Object.entries(answers)) {
      const names = Array.from({ length: Number(n) }, (_, i) => String(i));
      expect(Object.values(clusterColors(names))).toEqual(expected);
    }
  });
});
