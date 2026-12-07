import { describe, expect, it } from "vitest";
import { pValueText } from "./pvalue";

describe("pValueText", () => {
  it("writes small p-values with superscript exponents", () => {
    expect(pValueText(2.0e-8)).toBe("2.0 × 10⁻⁸");
    expect(pValueText(4.5e-65)).toBe("4.5 × 10⁻⁶⁵");
    expect(pValueText(0.0123)).toBe("0.012");
    expect(pValueText(0)).toBe("< 1 × 10⁻³⁰⁰");
    expect(pValueText(null)).toBe("–");
    expect(pValueText(0.00099)).not.toContain("^");
  });
});
