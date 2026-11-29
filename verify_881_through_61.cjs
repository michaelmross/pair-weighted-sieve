"use strict";

// Certify at least seven survivors at p = 881 with the actual phases
// fixed through 61. Run with Node.js. All verifier arithmetic is integral.
// The weights below are in units of 1/256, in increasing live-offset order.
const rowWeights = [
  70, 175, 115, 171, 144, 205, 212, 75, 203, 157, 211, 138, 194, 111,
  211, 214, 175, 222, 145, 190, 218, 208, 187, 202, 226, 253, 182, 204,
  216, 136, 113, 217, 168, 175, 244, 202, 210, 221, 135, 211, 242, 195,
  128, 222, 202, 216, 188, 207, 186, 146, 42, 228, 236, 154, 200, 0,
  189, 233, 232, 203, 175, 239, 205, 223, 221, 202, 198, 180, 234, 191,
  201, 177, 230, 203, 221, 173, 177, 233, 225, 235, 186, 224, 219, 185,
  224, 222, 234, 213, 239, 222, 180, 200, 218, 224, 185, 229, 211, 198,
  244, 204, 236, 226, 226, 219, 216, 229, 158, 210, 233, 122, 243, 223,
  234, 212, 227, 224, 152, 231, 243, 164, 207, 229, 177, 189, 219, 214,
  232, 256, 217, 241, 146, 220, 210, 247, 222, 217, 209, 208, 243, 125,
  226, 116, 240, 231, 215, 236, 242, 44, 221, 238, 207, 212, 256, 256,
  224, 220, 208, 238, 223, 232, 214, 223, 245, 209, 173, 127, 5, 219,
  123, 143, 69, 238, 235, 234, 227, 96, 225, 234, 145, 84, 176, 252,
  196, 226, 256, 222, 206, 181, 174, 230, 171, 227, 228, 231, 218, 194,
  206, 208, 194, 256, 256, 256, 209, 256, 256, 223, 227, 245, 219, 224,
  243, 193, 256, 254, 255, 216, 212, 234, 236, 216, 170, 254, 192, 242,
  224, 242, 230, 246, 189, 256, 198, 241, 221, 0, 256, 180, 220, 242,
  231, 234, 239, 240, 240, 248, 180, 224, 228, 233, 213, 256, 168, 237,
  227, 239, 178, 194, 200, 256, 223, 249, 253, 255, 224, 225, 256, 256,
  235, 207, 193, 153, 256, 243, 253, 224, 215, 245, 198, 239, 229, 175,
  247, 232, 242, 245, 167, 116, 239, 201, 256, 217, 206, 256, 240, 254,
  212, 218, 190, 225, 170, 164, 239, 238, 240, 216, 233, 184, 237, 238,
  211, 228, 243, 187, 228, 230, 206, 115, 236, 244, 177, 253, 232, 220,
  215, 256, 212, 139, 226, 237, 234, 234, 203, 218, 192, 237, 102, 223,
  220, 213, 218, 248, 222, 210, 248, 244, 123, 126, 225, 229, 220, 117,
  220, 249, 55, 170, 212, 212, 243, 210, 217, 189, 239, 246, 235, 206,
  139, 216, 237, 215, 188, 205, 235, 84, 204, 235, 231, 209, 156, 201,
  194, 193, 226, 230, 232, 159, 221, 122, 232, 126, 172, 186, 207, 230,
  199, 216, 155, 182, 200, 211, 146, 190, 208, 149, 44, 218, 221, 209,
  242, 226, 225, 208, 205, 209, 204, 211, 189, 93, 211, 203, 222, 232,
  233, 93, 37, 171, 210, 207, 130, 139, 201, 201, 190, 226, 228, 206,
  210, 73, 192, 221, 240, 210, 158, 183, 115, 158, 171, 206, 185, 163,
  159, 152, 210, 117, 158, 179, 217, 61, 135, 77, 191, 151, 160, 78
];

function verify881() {
  const p = 881;
  const prefix = 61;
  const length = 4 * p + 3;
  const unit = 256;
  const primes = [];
  for (let r = 2; r <= p; r++) {
    if (primes.every(q => r % q !== 0)) primes.push(r);
  }

  const fixed = primes.filter(r => r <= prefix);
  const free = primes.filter(r => r > prefix);
  const live = [];
  for (let j = 1; j <= length; j++) {
    if (fixed.every(r => (p * p + j) % r !== 0)) live.push(j);
  }
  if (live.length !== rowWeights.length) throw Error("Unexpected offset count");
  if (rowWeights.some(w => !Number.isInteger(w) || w < 0 || w > unit)) {
    throw Error("Invalid row weight");
  }

  const total = rowWeights.reduce((s, w) => s + w, 0);
  let coverCap = 0;
  for (const r of free) {
    const byPhase = Array(r).fill(0);
    live.forEach((j, i) => {
      const phaseThatCoversJ = (r - j % r) % r;
      byPhase[phaseThatCoversJ] += rowWeights[i];
    });

    // At 881 the only allowed phase is zero. At every other free
    // prime the root is nonzero, and its square determines the phase.
    let cap = 0;
    if (r === p) {
      cap = byPhase[0];
    } else {
      for (let x = 1; x <= (r - 1) / 2; x++) {
        cap = Math.max(cap, byPhase[x * x % r]);
      }
    }
    coverCap += cap;
  }
  const residual = total - coverCap;
  if (total !== 93481 || coverCap !== 91916 || residual <= 6 * unit) {
    throw Error("Certificate failed");
  }
  // The union of covered rows has weight at most coverCap; each
  // surviving row has weight at most unit. The ceiling is exact.
  return { p, prefix, length, live: live.length, free: free.length,
    unit, total, coverCap, residual, survivorsAtLeast: Math.ceil(residual / unit) };
}

if (typeof module !== "undefined") {
  module.exports = { verify881 };
  if (require.main === module) console.log(JSON.stringify(verify881(), null, 2));
}

