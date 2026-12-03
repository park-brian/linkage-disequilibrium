// What LDherit and LDcorrelation share (LDlink.py's ldherit and ldcorrelation routes, ldsc 3.0.1 regressions.py): the
// population name a route accepts, a prevalence parsed as the route parses it, and ldsc's heritability summary lines.
import { cFormatG, npStr4 } from "../pyfmt.js";
import { h2ObsToLiab } from "./regress.js";

/** the routes' pop check */
export const LDSC_POP = /^[A-Za-z0-9_+-]{1,64}$/;

/** _parse_probability_value: float(...) strictly between 0 and 1, re-printed with format(x, ".15g") */
export function probability(raw, field) {
  const s = String(raw).trim(),
    x = /^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?$/.test(s) || /^[+-]?(inf|infinity|nan)$/i.test(s)
      ? Number(s.replace(/^([+-]?)inf(inity)?$/i, "$1Infinity")) : NaN;
  if (Number.isNaN(x) && !/^[+-]?nan$/i.test(s)) throw new Error(`Invalid ${field}: value must be a number between 0 and 1 (exclusive).`);
  if (!(x > 0 && x < 1)) throw new Error(`Invalid ${field}: value must be between 0 and 1 (exclusive).`);
  return cFormatG(x, 15);
}

/** regressions.Hsq.summary for one annotation (no overlap), with P / K for the liability scale */
export function hsqSummary(h, P, K) {
  const liab = P != null && K != null, c = liab ? h2ObsToLiab(1, P, K) : 1, T = liab ? "Liability" : "Observed", out = [];
  out.push(`Total ${T} scale h2: ${npStr4(c * h.tot)} (${npStr4(c * h.tot_se)})`);
  out.push(`Lambda GC: ${npStr4(h.lambda_gc)}`);
  out.push(`Mean Chi^2: ${npStr4(h.mean_chisq)}`);
  out.push(`Intercept: ${npStr4(h.intercept)} (${npStr4(h.intercept_se)})`);
  if (h.mean_chisq > 1)
    out.push(h.ratio < 0 ? "Ratio < 0 (usually indicates GC correction)." : `Ratio: ${npStr4(h.ratio)} (${npStr4(h.ratio_se)})`);
  else out.push("Ratio: NA (mean chi^2 < 1)");
  return out.join("\n");
}
