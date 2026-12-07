/** P-values as text: 0.012, or 2.0 × 10⁻⁸ with real superscript digits (not "10^-8"), so they read the same in
 * tables, hover boxes and anywhere HTML <sup> isn't available. */
const SUPERSCRIPT: Record<string, string> = {
  "-": "⁻", "+": "", "0": "⁰", "1": "¹", "2": "²", "3": "³", "4": "⁴", "5": "⁵", "6": "⁶", "7": "⁷", "8": "⁸", "9": "⁹",
};

export function pValueText(p: number | null): string {
  if (p === null || Number.isNaN(p)) return "–";
  if (p === 0) return "< 1 × 10⁻³⁰⁰";
  if (p >= 0.001) return p.toFixed(3);
  const [mantissa, exponent] = p.toExponential(1).split("e");
  return `${mantissa} × 10${[...exponent].map((c) => SUPERSCRIPT[c] ?? c).join("")}`;
}
