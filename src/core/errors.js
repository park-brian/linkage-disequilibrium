// The core's one error: a code a caller can branch on, a message a person can read, and what it was about.
//   bad_input | not_found | ambiguous | not_in_1000g | multiallelic   a variant's status (core/variants.js), thrown
//                                                                     where one variant was asked for
//   unknown_population | chromosomes_differ                           a request the data cannot answer

export class LDError extends Error {
  constructor(code, message, extra = {}) { super(message); this.name = "LDError"; this.code = code; Object.assign(this, extra); }
}
