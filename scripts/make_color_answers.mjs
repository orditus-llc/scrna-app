// d3's own interpolateRainbow colors (the page's cluster colors, lib/clusterColors.ts) for 1 to 40
// groups, as the answer key for the Python port (scrna_analysis/colors.py) and for the page itself.
// Tests only. Run from the project folder with the scrna-ui environment:
//   conda run -n scrna-ui node scripts/make_color_answers.mjs
import { writeFileSync } from "node:fs";
import { createRequire } from "node:module";

const require = createRequire(new URL("../app/package.json", import.meta.url));
const { interpolateRainbow } = await import(require.resolve("d3-scale-chromatic"));
const out = {};
for (let n = 1; n <= 40; n++) out[n] = Array.from({ length: n }, (_, i) => interpolateRainbow(i / n));
writeFileSync(new URL("../tests/fixtures/colors/d3_rainbow.json", import.meta.url), JSON.stringify(out, null, 1));
console.log("Done:", out[8].join(" "));
