/**
 * Exact client-side CTMC math engine for pure birth-with-killing chains:
 *   Q_{k, k+1} = lambda_k > 0,   Q_{k, Delta} = mu_k >= 0,   gamma_k = lambda_k + mu_k.
 *
 * Uses nonnegative Uniformization (Jensen's method) with safe step-splitting so
 * every term is strictly nonnegative (zero catastrophic cancellation and immune
 * to confluent exit rates gamma_i = gamma_j).
 */

export interface AugmentedCTMCResult {
  q1: Float64Array;
  v1: Float64Array;
  occ1: Float64Array;
  q2: Float64Array;
  v2: Float64Array;
  occ2: Float64Array;
  S1: number;
  S2: number;
}

/**
 * Computes Poisson weights w[n] = exp(-r) * r^n / n! for r <= 14 until tail < 1e-17.
 */
function poissonWeights(r: number): Float64Array {
  if (r <= 0) {
    return new Float64Array([1]);
  }
  const maxCap = Math.ceil(r + 8 * Math.sqrt(r) + 32);
  const tmp = new Float64Array(maxCap + 1);
  let w = Math.exp(-r);
  tmp[0] = w;
  let last = 0;
  for (let n = 1; n <= maxCap; n++) {
    w = (w * r) / n;
    tmp[n] = w;
    last = n;
    if (n > r + 4 && w < 1e-17) {
      break;
    }
  }
  return tmp.subarray(0, last + 1);
}

/**
 * Computes column `startIdx` of exp(A * T) where A is lower-bidiagonal:
 *   A_{i, i} = -gams[i]   (0 <= i < K)
 *   A_{i+1, i} = lams[i]  (0 <= i < K - 1)
 */
export function expmBidiagCol(
  lams: ArrayLike<number>,
  gams: ArrayLike<number>,
  T: number,
  startIdx = 0
): Float64Array {
  const K = gams.length;
  const v = new Float64Array(K);
  if (startIdx < 0 || startIdx >= K) {
    return v;
  }
  v[startIdx] = 1;
  if (T <= 0) {
    return v;
  }

  let alpha = 0;
  for (let i = startIdx; i < K; i++) {
    if (gams[i] > alpha) alpha = gams[i];
  }
  if (alpha <= 0) {
    // Pure zero-rate trivial case
    return v;
  }

  const invAlpha = 1 / alpha;
  const diag = new Float64Array(K);
  const sub = new Float64Array(K);
  for (let i = startIdx; i < K; i++) {
    diag[i] = 1 - gams[i] * invAlpha;
  }
  for (let i = startIdx; i < K - 1; i++) {
    sub[i] = lams[i] * invAlpha;
  }

  const totalRateTime = alpha * T;
  const nSteps = Math.max(1, Math.ceil(totalRateTime / 12));
  const r = totalRateTime / nSteps;
  const weights = poissonWeights(r);
  const maxN = weights.length - 1;

  const cur = new Float64Array(K);
  const acc = new Float64Array(K);

  for (let step = 0; step < nSteps; step++) {
    const w0 = weights[0];
    for (let i = startIdx; i < K; i++) {
      const vi = v[i];
      cur[i] = vi;
      acc[i] = w0 * vi;
    }
    for (let n = 1; n <= maxN; n++) {
      const wn = weights[n];
      for (let i = K - 1; i > startIdx; i--) {
        const nextVal = diag[i] * cur[i] + sub[i - 1] * cur[i - 1];
        cur[i] = nextVal;
        acc[i] += wn * nextVal;
      }
      const nextStart = diag[startIdx] * cur[startIdx];
      cur[startIdx] = nextStart;
      acc[startIdx] += wn * nextStart;
    }
    for (let i = startIdx; i < K; i++) {
      v[i] = acc[i];
    }
  }

  return v;
}

/**
 * Exact causal exponential convolution (e_{g_0} * ... * e_{g_{n-1}})(T).
 * Uniformly accurate for distinct or confluent rates gamma_i = gamma_j.
 */
export function convExp(nodes: ArrayLike<number>, T: number): number {
  const n = nodes.length;
  if (n === 0 || T < 0) return 0;
  if (n === 1) return Math.exp(-nodes[0] * T);
  if (T === 0) return 0;

  if (n === 2) {
    const g0 = nodes[0];
    const g1 = nodes[1];
    const diff = g1 - g0;
    const x = diff * T;
    if (Math.abs(x) < 1e-5) {
      // Exact Taylor expansion of exp(-g0*T) * T * (1 - exp(-x)) / x
      const series = 1 - x / 2 + (x * x) / 6 - (x * x * x) / 24 + (x * x * x * x) / 120;
      return Math.exp(-g0 * T) * T * series;
    }
    return (Math.exp(-g0 * T) - Math.exp(-g1 * T)) / diff;
  }

  const ones = new Float64Array(n - 1);
  ones.fill(1);
  const col = expmBidiagCol(ones, nodes, T, 0);
  return col[n - 1];
}

/**
 * Guaranteed bracketed 1D root-finder (Brent's method with bisection safeguard)
 * for continuous monotone functions crossing zero on [a, b].
 */
export function bisect(
  f: (x: number) => number,
  a: number,
  b: number,
  tol = 1e-13,
  maxIter = 120
): number {
  let xa = a;
  let xb = b;
  let fa = f(xa);
  let fb = f(xb);
  if (fa === 0) return xa;
  if (fb === 0) return xb;
  if (fa * fb > 0) {
    throw new Error(`Invalid bisection bracket: f(${xa})=${fa}, f(${xb})=${fb}`);
  }
  let xc = xa;
  let fc = fa;
  let d = xb - xa;
  let e = d;

  for (let iter = 0; iter < maxIter; iter++) {
    if ((fb > 0 && fc > 0) || (fb < 0 && fc < 0)) {
      xc = xa;
      fc = fa;
      d = xb - xa;
      e = d;
    }
    if (Math.abs(fc) < Math.abs(fb)) {
      xa = xb;
      xb = xc;
      xc = xa;
      fa = fb;
      fb = fc;
      fc = fa;
    }
    const tol1 = 2 * Number.EPSILON * Math.abs(xb) + 0.5 * tol * (1 + Math.abs(xb));
    const xm = 0.5 * (xc - xb);
    if (Math.abs(xm) <= tol1 || fb === 0) {
      return xb;
    }
    if (Math.abs(e) >= tol1 && Math.abs(fa) > Math.abs(fb)) {
      const s = fb / fa;
      let p: number;
      let q: number;
      if (xa === xc) {
        p = 2 * xm * s;
        q = 1 - s;
      } else {
        const q0 = fa / fc;
        const r0 = fb / fc;
        p = s * (2 * xm * q0 * (q0 - r0) - (xb - xa) * (r0 - 1));
        q = (q0 - 1) * (r0 - 1) * (s - 1);
      }
      if (p > 0) q = -q;
      p = Math.abs(p);
      const min1 = 3 * xm * q - Math.abs(tol1 * q);
      const min2 = Math.abs(e * q);
      if (2 * p < (min1 < min2 ? min1 : min2)) {
        e = d;
        d = p / q;
      } else {
        d = xm;
        e = d;
      }
    } else {
      d = xm;
      e = d;
    }
    xa = xb;
    fa = fb;
    if (Math.abs(d) > tol1) {
      xb += d;
    } else {
      xb += xm > 0 ? tol1 : -tol1;
    }
    fb = f(xb);
  }
  return xb;
}

/**
 * Exact sparse O(K) augmented Uniformization propagator computing:
 *   q_k(t) = P_{k0}(K(t) = k)
 *   v_k(t) = (e_{gamma_k} * q_k)(t)  [so m_k(t) = v_k(t) / q_k(t)]
 *   occ_k(t) = integral_0^t q_k(s) ds
 * at two donor ages 0 < T1 < T2.
 */
export function solveAugmentedCTMC(
  lams: ArrayLike<number>,
  gams: ArrayLike<number>,
  T1: number,
  T2: number
): AugmentedCTMCResult {
  const K = gams.length;
  let alpha = 1;
  for (let i = 0; i < K; i++) {
    if (gams[i] > alpha) alpha = gams[i];
  }
  const invAlpha = 1 / alpha;
  const diag = new Float64Array(K);
  const sub = new Float64Array(K);
  for (let i = 0; i < K; i++) {
    diag[i] = 1 - gams[i] * invAlpha;
  }
  for (let i = 0; i < K - 1; i++) {
    sub[i] = lams[i] * invAlpha;
  }

  const q = new Float64Array(K);
  const v = new Float64Array(K);
  const o = new Float64Array(K);
  q[0] = 1;

  const curQ = new Float64Array(K);
  const curV = new Float64Array(K);
  const curO = new Float64Array(K);
  const accQ = new Float64Array(K);
  const accV = new Float64Array(K);
  const accO = new Float64Array(K);

  const advance = (deltaT: number) => {
    if (deltaT <= 0) return;
    const totalRateTime = alpha * deltaT;
    const nSteps = Math.max(1, Math.ceil(totalRateTime / 12));
    const r = totalRateTime / nSteps;
    const weights = poissonWeights(r);
    const maxN = weights.length - 1;

    for (let step = 0; step < nSteps; step++) {
      const w0 = weights[0];
      for (let i = 0; i < K; i++) {
        const qi = q[i];
        const vi = v[i];
        const oi = o[i];
        curQ[i] = qi;
        curV[i] = vi;
        curO[i] = oi;
        accQ[i] = w0 * qi;
        accV[i] = w0 * vi;
        accO[i] = w0 * oi;
      }
      for (let n = 1; n <= maxN; n++) {
        const wn = weights[n];
        // Update O and V from previous curQ before mutating curQ in reverse order
        for (let i = 0; i < K; i++) {
          const qi = curQ[i];
          const nextO = curO[i] + invAlpha * qi;
          const nextV = diag[i] * curV[i] + invAlpha * qi;
          curO[i] = nextO;
          curV[i] = nextV;
          accO[i] += wn * nextO;
          accV[i] += wn * nextV;
        }
        for (let i = K - 1; i > 0; i--) {
          const nextQ = diag[i] * curQ[i] + sub[i - 1] * curQ[i - 1];
          curQ[i] = nextQ;
          accQ[i] += wn * nextQ;
        }
        const nextQ0 = diag[0] * curQ[0];
        curQ[0] = nextQ0;
        accQ[0] += wn * nextQ0;
      }
      for (let i = 0; i < K; i++) {
        q[i] = accQ[i];
        v[i] = accV[i];
        o[i] = accO[i];
      }
    }
  };

  advance(T1);
  const q1 = q.slice();
  const v1 = v.slice();
  const occ1 = o.slice();

  advance(T2 - T1);
  const q2 = q.slice();
  const v2 = v.slice();
  const occ2 = o.slice();

  let S1 = 0;
  let S2 = 0;
  for (let i = 0; i < K; i++) {
    S1 += q1[i];
    S2 += q2[i];
  }

  return { q1, v1, occ1, q2, v2, occ2, S1, S2 };
}

/**
 * Algorithm 1 (Theorem 2): Constructive globally convergent two-age 1D-bisection inversion.
 * Recovers missing S2 algebraically and recovers (gamma_k, lambda_{k-1}, mu_{k-1}) inductively.
 */
export interface TwoAgeInversionResult {
  S2Recovered: number;
  gams: number[];
  lams: number[];
  mus: number[];
}

export function invertTwoAge(
  p1: ArrayLike<number>,
  p2: ArrayLike<number>,
  S1: number,
  T1: number,
  T2: number,
  numStates: number
): TwoAgeInversionResult {
  const S2Recovered = Math.pow(S1 * p1[0], T2 / T1) / p2[0];
  const gams: number[] = [-Math.log(S1 * p1[0]) / T1];
  const lams: number[] = [];

  for (let k = 1; k < numStates; k++) {
    const targetH = (S2Recovered * p2[k]) / (S1 * p1[k]);
    const Hk = (gProbe: number) => {
      const nodes = [...gams, gProbe];
      return convExp(nodes, T2) / convExp(nodes, T1);
    };
    let gLo = 1e-6;
    while (Hk(gLo) < targetH && gLo > 1e-12) {
      gLo *= 0.1;
    }
    let gHi = Math.max(2, gams[k - 1] * 2);
    while (Hk(gHi) > targetH && gHi < 1e4) {
      gHi *= 2;
    }
    const gk = bisect((g) => Hk(g) - targetH, gLo, gHi, 1e-13, 120);
    let prodPrev = 1;
    for (let j = 0; j < lams.length; j++) prodPrev *= lams[j];
    const lamKm1 = (S1 * p1[k]) / (prodPrev * convExp([...gams, gk], T1));
    gams.push(gk);
    lams.push(lamKm1);
  }

  const mus: number[] = [];
  for (let k = 0; k < numStates - 1; k++) {
    mus.push(Math.max(0, gams[k] - lams[k]));
  }

  return { S2Recovered, gams, lams, mus };
}
