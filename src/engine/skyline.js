// 天空直接映射 (平行光 → 发散光) 的闭式工具. 不经过三维晕面, 只用平行光的链式公式与它对晶体转动的解析导数.
//
//   对应关系: 空间一点 X 处的晶体, 看灯的方向 s、被眼睛看到的方向 d. 把 s 当太阳 (高度 h, 方位转到 0), d 就是这个
//     太阳高度下平行光晕上的一个点 E. 反过来: 平行光晕点 (h, E) ↔ 空间点 X, 一一对应 (lib: warp).
//   所以晕面 = 平行光参数空间 (h, u, v) 里一张二维面 S 的像:
//     一自由度 S = { v = v0 };  二自由度焦散面 S = { J = 0 };  二自由度边界像 S = { m_i = 0 } (某个成立条件取等).
//
//   真折痕 (尖点脊线): 晕面在三维里真的有一条棱 ⟺ 固定 h, 沿 S 走时晕点不动:
//       μ = | −F_v·E_u + F_u·E_v | / |∇F| = 0        (F = 定义 S 的函数; μ = 沿 S 每转 1 弧度晕点走多少弧度)
//     一自由度就是 E_α = 0 (平行光弧在天空里掉头), 焦散面就是焦散线的尖点 (核方向切于 J = 0).
//   用途: 球壳法网格把层线上 "折回" 的点连成折叠线, 判据是取样点上的弦夹角 —— 很窄的圈 / 很尖的 V 也会触发
//     (Parry 3-5-6-8 对称面上的窄圈、柱晶切弧 V 底、板晶幻日两条边界线并在一起的那条边). 这里逐点用闭式 μ 判真假.

import { PathCtx, OMode, orientOf, K, SqK } from './lp.js';
import { lpFaceFromCompact } from './crystal.js';
import { gPiece } from './region.js';

const DEG = Math.PI / 180, TWO = 2 * Math.PI;

/**
 * 平行光链 + 对晶体转动的解析导数 (运算次序同 lp.js chain3). 不碰 LP 的全局太阳.
 *   K = makeChain(P, om, fx);  K.setSun(h);  K.chainD(u, v);  结果在 K.R:
 *     E  晕点方向 (太阳在方位 0、高度 h);  C[3k..3k+2] = ∂E/∂ω_k (晶体绕世界轴 k 转)
 *     Er, Cr  出射处去掉开方的光滑延拓 (在出射临界面上与 E 相同, 两侧都有定义)
 *     m[i]  各成立条件的余量 (> 0 成立): m[0] 入射面被照到, m[1..n−2] 内反射打得到面, m[n−1] 出射不全反射;  dm[3i+k] = ∂m_i/∂ω_k
 *     M = min m, bind = 是哪一个;  w2 = 第二个自由转轴 (世界系; 第一个是竖直轴)
 *   导数换算: ∂/∂u = 绕 ẑ (k = 2);  ∂/∂v = 绕 w2;  太阳升高 (晶体不动): ∂E/∂h = C·ŷ − ŷ×E, ∂m/∂h = dm·ŷ
 */
export function makeChain(P, om, fx) {
  const nF = P.faces.length;
  if (nF < 2) throw new Error('skyline: single-face path');
  const cf = P.coef;
  const _e = new Float64Array(9), U = new Float64Array(3 * nF), dP = new Float64Array(9), dU = new Float64Array(3);
  const R = { E: new Float64Array(3), C: new Float64Array(9), Er: new Float64Array(3), Cr: new Float64Array(9), m: new Float64Array(nF), dm: new Float64Array(3 * nF),
              M: 0, bind: 0, w2: new Float64Array(3), ch: 1, sh: 0, h: 0, nF };
  const sF = Math.sin(fx), cF = Math.cos(fx);
  function setSun(h) { R.h = h; R.ch = Math.cos(h); R.sh = Math.sin(h); }
  function du(i, k) { const x = U[3 * i], y = U[3 * i + 1], z = U[3 * i + 2]; if (k === 0) { dU[0] = 0; dU[1] = -z; dU[2] = y; } else if (k === 1) { dU[0] = z; dU[1] = 0; dU[2] = -x; } else { dU[0] = -y; dU[1] = x; dU[2] = 0; } }
  function chainD(u, v) {
    const e = orientOf(om, fx, u, v, _e), Ax = R.ch, Az = R.sh, m = R.m, dm = R.dm;
    if (om === OMode.ZenFree) { R.w2[0] = -Math.sin(u); R.w2[1] = Math.cos(u); R.w2[2] = 0; } else { R.w2[0] = sF * Math.cos(u); R.w2[1] = sF * Math.sin(u); R.w2[2] = cF; }
    for (let i = 0; i < nF; i++) for (let k = 0; k < 3; k++) U[3 * i + k] = cf[3 * i] * e[k] + cf[3 * i + 1] * e[3 + k] + cf[3 * i + 2] * e[6 + k];
    let ux = U[0], uy = U[1], uz = U[2];
    const g0 = Ax * ux + Az * uz, s0 = Math.sqrt(g0 * g0 + K), t0 = -g0 + s0;
    let Px = Ax + t0 * ux, Py = t0 * uy, Pz = Az + t0 * uz;
    m[0] = g0;
    for (let k = 0; k < 3; k++) { du(0, k); const dg = Ax * dU[0] + Az * dU[2], dt = -dg * t0 / s0; dm[k] = dg; dP[3 * k] = dt * ux + t0 * dU[0]; dP[3 * k + 1] = dt * uy + t0 * dU[1]; dP[3 * k + 2] = dt * uz + t0 * dU[2]; }
    let M = g0, bind = 0;
    for (let i = 1; i < nF - 1; i++) {
      ux = U[3 * i]; uy = U[3 * i + 1]; uz = U[3 * i + 2];
      const q = Px * ux + Py * uy + Pz * uz;
      for (let k = 0; k < 3; k++) {
        du(i, k);
        const dq = dP[3 * k] * ux + dP[3 * k + 1] * uy + dP[3 * k + 2] * uz + Px * dU[0] + Py * dU[1] + Pz * dU[2];
        dm[3 * i + k] = -dq;
        dP[3 * k] -= 2 * (dq * ux + q * dU[0]); dP[3 * k + 1] -= 2 * (dq * uy + q * dU[1]); dP[3 * k + 2] -= 2 * (dq * uz + q * dU[2]);
      }
      Px -= 2 * q * ux; Py -= 2 * q * uy; Pz -= 2 * q * uz;
      m[i] = -q; if (-q < M) { M = -q; bind = i; }
    }
    const j = nF - 1; ux = U[3 * j]; uy = U[3 * j + 1]; uz = U[3 * j + 2];
    const qE = Px * ux + Py * uy + Pz * uz, sE = Math.sqrt(qE * qE - K), tE = -qE - sE;      // 出射不成立时 sE = NaN
    m[j] = -(qE + SqK); if (m[j] < M) { M = m[j]; bind = j; }
    R.M = M; R.bind = bind;
    const E = R.E, C = R.C, Er = R.Er, Cr = R.Cr;
    for (let k = 0; k < 3; k++) {
      du(j, k);
      const dq = dP[3 * k] * ux + dP[3 * k + 1] * uy + dP[3 * k + 2] * uz + Px * dU[0] + Py * dU[1] + Pz * dU[2];
      dm[3 * j + k] = -dq;
      const dt = dq * tE / sE;
      C[3 * k] = dP[3 * k] + dt * ux + tE * dU[0]; C[3 * k + 1] = dP[3 * k + 1] + dt * uy + tE * dU[1]; C[3 * k + 2] = dP[3 * k + 2] + dt * uz + tE * dU[2];
      Cr[3 * k] = dP[3 * k] - dq * ux - qE * dU[0]; Cr[3 * k + 1] = dP[3 * k + 1] - dq * uy - qE * dU[1]; Cr[3 * k + 2] = dP[3 * k + 2] - dq * uz - qE * dU[2];
    }
    E[0] = Px + tE * ux; E[1] = Py + tE * uy; E[2] = Pz + tE * uz;
    Er[0] = Px - qE * ux; Er[1] = Py - qE * uy; Er[2] = Pz - qE * uz;
    return R;
  }
  return { R, setSun, chainD };
}

/** 场景 → 链. 一自由度 (dof 1): u = α, v 固定 = (θ − 90°);  柱晶: ζ 固定;  Lowitz: θ 固定. */
export function chainOf(fpCompact, dof, lowitz, zetaDeg, thetaDeg) {
  const P = new PathCtx(fpCompact.map(lpFaceFromCompact));
  const om = dof === 2 && lowitz ? OMode.ZenFree : OMode.ZetaFixed;
  const fx = dof === 2 && lowitz ? (thetaDeg - 90) * DEG : zetaDeg * DEG;
  const Kc = makeChain(P, om, fx);
  Kc.v0 = (thetaDeg - 90) * DEG; Kc.nF = P.faces.length;
  return Kc;
}

/**
 * 折痕判据. surf: { kind: 'dof1' } | { kind: 'J' } | { kind: 'm', i, off }  (m_i = off 这张面; i = 第几个成立条件, 出射临界 = nF − 1;
 *   off = 0 掠射 / 临界, off = √(n²−1) 部分反射的蓝边)
 *   judge(X, L, Ey) → { mu, dist }:  mu = 在 X 对应的平行光点附近 (天空里 tolDeg 以内) 沿 S 的 min μ;  dist = 找到的原像离 X 的
 *   天空角距 (度). 没找到原像: mu = NaN. 真折痕 mu ≈ 0 (二分到 1e-9 量级), 其余是 1e-3 … 1.
 *   连着判一条线上的点时会接着上一个点的解走 (不用每点重新扫网格).
 */
export function makeCreaseJudge(Kc, surf, tolDeg = 1.0) {
  const R = Kc.R, kind = surf.kind, mi = surf.i | 0, off = +surf.off || 0, exitS = kind === 'm' && mi === Kc.nF - 1;
  const St = { u: 0, v: 0, F: 0, Fu: 0, Fv: 0, mu: 0, dist: 0, E: new Float64Array(3), ok: false };
  const Et = new Float64Array(3);
  let last = null;                                   // 上一个点解出的 (u, v)
  const Jof = (u, v) => {
    Kc.chainD(u, v);
    const C = R.C, E = R.E, w = R.w2, ax = C[6], ay = C[7], az = C[8];
    const bx = C[0] * w[0] + C[3] * w[1] + C[6] * w[2], by = C[1] * w[0] + C[4] * w[1] + C[7] * w[2], bz = C[2] * w[0] + C[5] * w[1] + C[8] * w[2];
    return E[0] * (ay * bz - az * by) + E[1] * (az * bx - ax * bz) + E[2] * (ax * by - ay * bx);
  };
  // 在 (u, v) 处算 F、∇F、μ、到目标的距离
  const ev = (u, v) => {
    let F, Fu, Fv;
    if (kind === 'J') { const d = 2e-6; Fu = (Jof(u + d, v) - Jof(u - d, v)) / (2 * d); Fv = (Jof(u, v + d) - Jof(u, v - d)) / (2 * d); F = Jof(u, v); }
    else {
      Kc.chainD(u, v);
      if (kind === 'm') { const dm = R.dm, w = R.w2; F = R.m[mi] - off; Fu = dm[3 * mi + 2]; Fv = dm[3 * mi] * w[0] + dm[3 * mi + 1] * w[1] + dm[3 * mi + 2] * w[2]; }
      else { F = v - Kc.v0; Fu = 0; Fv = 1; }
    }
    const C = exitS ? R.Cr : R.C, E = exitS ? R.Er : R.E, w = R.w2;
    const ax = C[6], ay = C[7], az = C[8];
    const bx = C[0] * w[0] + C[3] * w[1] + C[6] * w[2], by = C[1] * w[0] + C[4] * w[1] + C[7] * w[2], bz = C[2] * w[0] + C[5] * w[1] + C[8] * w[2];
    const g = Math.hypot(Fu, Fv) || 1e-300;
    St.u = u; St.v = v; St.F = F; St.Fu = Fu; St.Fv = Fv;
    St.mu = Math.hypot(-Fv * ax + Fu * bx, -Fv * ay + Fu * by, -Fv * az + Fu * bz) / g;
    St.E[0] = E[0]; St.E[1] = E[1]; St.E[2] = E[2];
    const dx = E[0] - Et[0], dy = E[1] - Et[1], dz = E[2] - Et[2];
    St.dist = 2 * Math.asin(Math.min(1, 0.5 * Math.hypot(dx, dy, dz))) / DEG;
    St.ok = Number.isFinite(St.dist) && Number.isFinite(St.mu);
    return St;
  };
  // 投回 S (沿 ∇F 的牛顿步)
  const proj = (u, v) => {
    if (kind === 'dof1') return ev(u, Kc.v0);
    let s = ev(u, v);
    for (let it = 0; it < 6 && s.ok; it++) {
      const g2 = s.Fu * s.Fu + s.Fv * s.Fv;
      if (!(g2 > 0) || Math.abs(s.F) < 1e-13 * Math.sqrt(g2)) break;
      let du = -s.F * s.Fu / g2, dv = -s.F * s.Fv / g2;
      const l = Math.hypot(du, dv); if (l > 0.05) { du *= 0.05 / l; dv *= 0.05 / l; }
      s = ev(s.u + du, s.v + dv);
    }
    return s;
  };
  // 沿 S 走一步 (带符号弧长 ds), 再投回
  const step = (u, v, Fu, Fv, ds) => { const g = Math.hypot(Fu, Fv) || 1; return proj(u - ds * Fv / g, v + ds * Fu / g); };
  const snap = s => ({ u: s.u, v: s.v, Fu: s.Fu, Fv: s.Fv, mu: s.mu, dist: s.dist, ok: s.ok });
  // 从 S 上一点出发, 沿 S 把到目标的天空距离降到局部最小
  const descend = p0 => {
    let p = p0, ds = 0.01;
    for (let it = 0; it < 400 && ds > 1e-9; it++) {
      const a = snap(step(p.u, p.v, p.Fu, p.Fv, ds)), b = snap(step(p.u, p.v, p.Fu, p.Fv, -ds));
      const q = a.ok && (!b.ok || a.dist <= b.dist) ? a : b;
      if (q.ok && q.dist < p.dist) p = q; else ds *= 0.5;
    }
    return p;
  };
  // 网格找种子: 一自由度扫 u; 二自由度扫 (u, v) 上 F 变号的格边 (m 的延拓 / J 都处处有定义)
  const seedScan = () => {
    const cands = [];
    if (kind === 'dof1') {
      const N = 720;
      for (let i = 0; i < N; i++) { const s = ev(TWO * i / N, Kc.v0); if (s.ok) cands.push([s.dist, s.u, s.v]); }
    } else {
      const N = 144, Fg = new Float64Array(N * N), Dg = new Float64Array(N * N);
      for (let i = 0; i < N; i++) for (let j = 0; j < N; j++) {
        const u = TWO * i / N, v = TWO * j / N;
        let F;
        if (kind === 'J') F = Jof(u, v); else { Kc.chainD(u, v); F = R.m[mi] - off; }
        const E = exitS ? R.Er : R.E;
        Fg[i * N + j] = F; Dg[i * N + j] = Math.hypot(E[0] - Et[0], E[1] - Et[1], E[2] - Et[2]);
      }
      for (let i = 0; i < N; i++) for (let j = 0; j < N; j++) {
        const k = i * N + j, k1 = ((i + 1) % N) * N + j, k2 = i * N + (j + 1) % N, f = Fg[k];
        if (!Number.isFinite(f) || !Number.isFinite(Dg[k])) continue;
        if ((Number.isFinite(Fg[k1]) && (Fg[k1] < 0) !== (f < 0)) || (Number.isFinite(Fg[k2]) && (Fg[k2] < 0) !== (f < 0))) cands.push([Dg[k], TWO * i / N, TWO * j / N]);
      }
    }
    cands.sort((a, b) => a[0] - b[0]);
    return cands.slice(0, 6);
  };
  const solveFrom = (u, v) => { const s = proj(u, v); if (!s.ok || (kind !== 'dof1' && Math.abs(s.F) > 1e-9 * Math.hypot(s.Fu, s.Fv))) return null; return descend(snap(s)); };
  // 在目标附近 (dist < tol) 沿 S 两侧扫 μ 的最小值, 再黄金分割
  const minMu = p0 => {
    let best = p0;
    const pts = [p0];
    for (const sg of [1, -1]) {
      let p = p0, ds = 2e-3;
      for (let it = 0; it < 1500; it++) {
        const q = snap(step(p.u, p.v, p.Fu, p.Fv, sg * ds));
        if (!q.ok || q.dist > tolDeg) break;
        if (sg > 0) pts.push(q); else pts.unshift(q);
        if (q.mu < best.mu) best = q;
        p = q;
      }
    }
    const k = pts.indexOf(best);
    // best 两侧各一步之间做黄金分割 (μ 在零点是 V 形, 单峰)
    let a = pts[Math.max(0, k - 1)], b = pts[Math.min(pts.length - 1, k + 1)];
    if (a === b) return best;
    const along = (p, q, t) => proj(p.u + t * (q.u - p.u), p.v + t * (q.v - p.v));
    const gr = 0.6180339887498949;
    let lo = 0, hi = 1, x1 = hi - gr * (hi - lo), x2 = lo + gr * (hi - lo), f1 = along(a, b, x1).mu, f2 = along(a, b, x2).mu;
    for (let it = 0; it < 60; it++) {
      if (f1 < f2) { hi = x2; x2 = x1; f2 = f1; x1 = hi - gr * (hi - lo); f1 = along(a, b, x1).mu; }
      else { lo = x1; x1 = x2; f1 = f2; x2 = lo + gr * (hi - lo); f2 = along(a, b, x2).mu; }
    }
    const s = snap(along(a, b, 0.5 * (lo + hi)));
    return s.ok && s.mu < best.mu ? s : best;
  };
  return function judge(X, L, Ey) {
    const dx = X[0] - Ey[0], dy = X[1] - Ey[1], dz = X[2] - Ey[2], r = Math.hypot(dx, dy, dz);
    const sx = L[0] - X[0], sy = L[1] - X[1], sz = L[2] - X[2], sl = Math.hypot(sx, sy, sz);
    if (!(r > 0) || !(sl > 0)) return { mu: NaN, dist: NaN };
    const az = Math.atan2(sy, sx), ca = Math.cos(az), sa = Math.sin(az);
    Kc.setSun(Math.asin(Math.max(-1, Math.min(1, sz / sl))));
    Et[0] = (dx * ca + dy * sa) / r; Et[1] = (-dx * sa + dy * ca) / r; Et[2] = dz / r;
    let p = last ? solveFrom(last.u, last.v) : null;
    if (!p || !(p.dist < tolDeg)) {
      p = null;
      for (const c of seedScan()) { const q = solveFrom(c[1], c[2]); if (q && (!p || q.dist < p.dist)) p = q; if (p && p.dist < 0.02) break; }
    }
    if (!p || !(p.dist < tolDeg)) { last = null; return { mu: NaN, dist: p ? p.dist : NaN }; }
    const b = minMu(p);
    last = { u: b.u, v: b.v };
    return { mu: b.mu, dist: p.dist };
  };
}

/** 网页里的曲面名 ('caustic' | 'entry' | 'exit' | 'degN' | 'seamN' | 'blueN') → 判据用的 surf. 认不出 → null */
export function surfOfName(name, nF) {
  if (!name || name === 'caustic') return { kind: 'J' };
  if (name === 'entry') return { kind: 'm', i: 0 };
  if (name === 'exit') return { kind: 'm', i: nF - 1 };
  const m = /^(deg|seam|blue)(\d+)$/.exec(name);
  if (!m) return null;
  const i = parseInt(m[2], 10);
  if (!(i >= 1 && i <= nF - 2)) return null;
  return { kind: 'm', i, off: m[1] === 'blue' ? SqK : 0 };
}

/**
 * 把折叠线按闭式判据筛一遍: 只留真折痕 (μ < muTol) 的连续段 (≥ 2 个点). 判不了的点 (没找到原像) 保持原样留着.
 *   special: [{ kind, p, d }] → 新的数组 (焦线等其它种类原样); stat: { kept, dropped, unknown } (点数)
 */
export function filterFolds(special, judge, L, Ey, stat = {}, muTol = 1e-5) {
  const out = [];
  stat.kept = stat.kept || 0; stat.dropped = stat.dropped || 0; stat.unknown = stat.unknown || 0;
  for (const f of special) {
    if (f.kind !== 'fold') { out.push(f); continue; }
    const n = f.p.length / 3, keep = new Uint8Array(n);
    for (let i = 0; i < n; i++) {
      const j = judge([f.p[3 * i], f.p[3 * i + 1], f.p[3 * i + 2]], L, Ey);
      if (Number.isNaN(j.mu)) { keep[i] = 1; stat.unknown++; } else if (j.mu < muTol) { keep[i] = 1; stat.kept++; } else stat.dropped++;
    }
    for (let i = 0; i < n;) {
      if (!keep[i]) { i++; continue; }
      let j = i; while (j + 1 < n && keep[j + 1]) j++;
      if (j > i) out.push({ kind: 'fold', p: f.p.slice(3 * i, 3 * j + 3), d: f.d.slice(3 * i, 3 * j + 3) });
      i = j + 1;
    }
  }
  return out;
}

// ====================================================================================================================
// 天空轮廓 (晕在天球上占的区域的边界线), 闭式条件 + 与灯无关:
//   线是平行光参数 (h, u, v) 里的曲线, 条件里没有灯 → 追一次 (bake); 换灯 (仰角、距离、眼高) 只把线上的点逐个平移 (lamp).
//   一自由度 (v 固定):  F  折叠线 Φ(E_u) = 0;   M_i  平行光弧的末端点 (m_i = 0) 随 h 的轨迹;   P  h = Σ 的平行光弧 (灯当太阳)
//   二自由度:  A  降秩线 k̃ = 0 (J = 0 且 Φ = 0, 即观测者焦散线);   B_i  成立条件 m_i = 0 的面上 k̃ 贴着这张面;
//              C_ij  两个成立条件同时取等;   D  h = Σ: 灯当太阳的平行光晕的焦散线 J = 0 与边界线 m_i = 0
//   截断边 T (灯到晶体的距离上限 τm·D, 同引擎晕面网格与边界线的截断 —— 网页的「截断距离」就是离灯的距离; 条件里有灯, 每换一次灯重追):
//     像恰好在截断距离上 ⟺ |P| = q = 1/τm ⟺ G = 1 + 2κ(W·E) + κ² − q² = 0,  κ = (q sin Σ − sin h) / E_z  (κ 是一次式, 不用解二次方程);
//     一自由度: G = 0 这条线;  二自由度: 截断面与焦散面 / 各成立条件面的交线 (G = J = 0 / G = m_i = 0), 全画时再加截断面上的折叠 k̃·∇G = 0.
//   区域切线 R (冰晶的有效区域, 见 region.js; 每换一次灯重追): 晕面与区域的每一块面 g_k = 0 的交线. 一自由度 {v = v0, g_k = 0};
//     二自由度 {J = 0, g_k = 0} (焦散面) / {m_i = 0, g_k = 0} (边界面). g_k 在晶体位置 X = ρ·d 上取值, 两个像各一支.
//     体积区域: 其余各条线只留区域里面的部分 (逐点判, 进出处二分); 面区域: 晕 = 晕面与这张面的交线, 只有 R 线.
//   Φ(τ) = −E_y·τ_z − c·E·(E_h × τ),  c = cos h·(cos h·E_z − sin h·E_x);   k̃ = (c·J, Φ(E_v), −Φ(E_u)) = 像不动的方向
//   平移 (warpPt): 太阳 W = (cos h, 0, sin h), 晕点 E → 灯的方向 P = W + κE (κ > 0) 落在高度 Σ 上 (二次方程, 至多两个像);
//     把 P 转到方位 0: 像的方向 = E 绕天顶转 −方位(P), 离眼 ρ = κ/|P| (灯距为 1), 离灯 τ = 1/|P|.
// 对账见 halotheories/myown/发散光天空直接映射 (outline.mjs / outline2.mjs: 引擎 obs1 / obs2、三维边界线、漏水检验).

const WREC = 7;
/** 平移: out[o + 7b] (b = 0, 1 两个像) = [有效余量 (> 0 才有像), 方向 x, y, z, 权重, ρ, τ] */
export function warpPt(ch, sh, Ex, Ey, Ez, sinS, tauMax, out, o) {
  const c = ch * Ex + sh * Ez, s2 = sinS * sinS;
  const a2 = Ez * Ez - s2, a1 = sh * Ez - s2 * c, a0 = sh * sh - s2;
  const disc = a1 * a1 - a2 * a0;
  out[o] = out[o + WREC] = -1;
  if (!(disc >= 0)) return;
  const sq = Math.sqrt(disc);
  for (let b = 0; b < 2; b++) {
    const q = o + WREC * b, sgn = b === 0 ? 1 : -1, num = -a1 + sgn * sq;
    let k;
    if (Math.abs(a2) > 1e-14 && Math.abs(num) > 1e-9 * (Math.abs(a1) + sq)) k = num / a2;
    else { const den = -a1 - sgn * sq; k = Math.abs(den) > 1e-300 ? a0 / den : NaN; }
    if (!(k > 0) || !Number.isFinite(k)) { out[q] = -1; continue; }
    const Px = ch + k * Ex, Py = k * Ey, Pz = sh + k * Ez, Pn = Math.sqrt(Px * Px + Py * Py + Pz * Pz);
    if (Pz * sinS < 0 || !(Pn > 1e-12)) { out[q] = -1; continue; }                 // 平方引进的假根 (落在 −Σ 的等高圈上)
    const r = Math.hypot(Px, Py);
    if (!(r > 1e-12)) { out[q] = -1; continue; }
    const cb = Px / r, sb = Py / r, rho = k / Pn, tau = 1 / Pn;
    out[q + 1] = Ex * cb + Ey * sb; out[q + 2] = -Ex * sb + Ey * cb; out[q + 3] = Ez;
    out[q + 4] = 1; out[q + 5] = rho; out[q + 6] = tau;
    out[q] = Math.min(disc, rho - 1e-6, tau - 1e-6, tauMax - tau);
  }
}
// 有没有像: 灯的方向 P(κ) 沿太阳 → 晕点的大圆弧走, 高度的正弦 f(κ) = (sin h + κE_z)/|W + κE| 从 sin h 到 E_z, 中间至多一个极值.
//   sin Σ 在值域下面 → −1, 上面 → +1, 里面 → 0. 一段线两端一个 −1 一个 +1 时中间必有一截有像 (平板晶体的像只在 h 的一个窄带里)
function imgClass(ch, sh, Ex, Ez, sinS) {
  const c = ch * Ex + sh * Ez;
  let lo = Math.min(sh, Ez), hi = Math.max(sh, Ez);
  const den = sh - c * Ez, k = den !== 0 ? (Ez - sh * c) / den : -1;
  if (k > 0 && Number.isFinite(k)) { const f = (sh + k * Ez) / Math.sqrt(1 + 2 * k * c + k * k); if (f < lo) lo = f; if (f > hi) hi = f; }
  return sinS < lo ? -1 : sinS > hi ? 1 : 0;
}

/**
 * 天空轮廓. O = makeOutline(Kc, dof);  O.bake() (与灯无关, 只做一次);  O.lamp(Σ 弧度, τmax) → [{ cls, i, j, dir: Float32Array, rho: Float32Array }]
 *   (每条折线: 视方向 + 离眼距离 ρ (灯距为 1); cls = 'A' | 'B' | 'C' | 'D' | 'F' | 'M' | 'P'; D / P 的 ρ = 0: 晶体贴在眼前)
 */
export function makeOutline(Kc, dof, opts = {}) {
  const R = Kc.R, nF = Kc.nF, jX = nF - 1, v0 = Kc.v0;
  const STEP = (opts.stepDeg || 0.25) * DEG, SKY = Math.cos((opts.skyDeg || 0.15) * DEG);
  const mod2 = x => { x %= TWO; return x < 0 ? x + TWO : x; };
  let hSig = 0;
  const Q = { J: 0, Pu: 0, Pv: 0, kh: 0, ku: 0, kv: 0, nu: 0, nv: 0 };
  function quant(reg) {
    const E = reg ? R.Er : R.E, C = reg ? R.Cr : R.C, w = R.w2, ch = R.ch, sh = R.sh;
    const ux = C[6], uy = C[7], uz = C[8];
    const vx = C[0] * w[0] + C[3] * w[1] + C[6] * w[2], vy = C[1] * w[0] + C[4] * w[1] + C[7] * w[2], vz = C[2] * w[0] + C[5] * w[1] + C[8] * w[2];
    const hx = C[3] - E[2], hy = C[4], hz = C[5] + E[0];                       // ∂E/∂h = C·ŷ − ŷ×E
    const c = ch * (ch * E[2] - sh * E[0]);
    const ax = c * hx - E[1] * E[1], ay = c * hy + E[1] * E[0], az = c * hz;    // Ã = c·E_h + E_y·(ẑ×E);  Φ(τ) = −det[E, Ã, τ]
    const det = (x1, y1, z1, x2, y2, z2) => E[0] * (y1 * z2 - z1 * y2) + E[1] * (z1 * x2 - x1 * z2) + E[2] * (x1 * y2 - y1 * x2);
    Q.J = det(ux, uy, uz, vx, vy, vz); Q.Pu = -det(ax, ay, az, ux, uy, uz); Q.Pv = -det(ax, ay, az, vx, vy, vz);
    Q.kh = c * Q.J; Q.ku = Q.Pv; Q.kv = -Q.Pu; Q.nu = Math.hypot(ux, uy, uz); Q.nv = Math.hypot(vx, vy, vz);
  }
  // 截断面 (离灯 τm) G 及其梯度 (解析). qT = 1/τm, aL = qT·sin Σ (每换一次灯设一次).
  //   P = W + κE 的高度是 Σ 且 |P| = qT ⟹ sin h + κE_z = aL ⟹ κ = (aL − sin h)/E_z; G = |P|² − qT² (< 0: 像比 τm 远)
  let qT = 0, aL = 0, tauM = Infinity;
  const TG = { G: 0, Gh: 0, Gu: 0, Gv: 0, kap: 0 };
  function trunc(reg, grad) {
    const E = reg ? R.Er : R.E, ch = R.ch, sh = R.sh;
    const den = E[2], kap = (aL - sh) / den, c = ch * E[0] + sh * E[2];
    TG.kap = kap; TG.G = 1 + 2 * kap * c + kap * kap - qT * qT;
    if (!grad) return;
    const C = reg ? R.Cr : R.C, w = R.w2;
    const ux = C[6], uz = C[8], vx = C[0] * w[0] + C[3] * w[1] + C[6] * w[2], vz = C[2] * w[0] + C[5] * w[1] + C[8] * w[2];
    const hx = C[3] - E[2], hz = C[5] + E[0];
    const cH = -sh * E[0] + ch * E[2] + ch * hx + sh * hz, cU = ch * ux + sh * uz, cV = ch * vx + sh * vz;
    const kH = -(ch + kap * hz) / den, kU = -kap * uz / den, kV = -kap * vz / den, f = 2 * (c + kap);
    TG.Gh = 2 * kap * cH + f * kH; TG.Gu = 2 * kap * cU + f * kU; TG.Gv = 2 * kap * cV + f * kV;
  }
  // 区域切线用: 晕点 (当前链上的 E 或 Er) 第 b 个像的晶体位置 (眼为原点, 灯距为 1) → _X; 没有这个像 → 余量 ≤ 0
  const _w = new Float64Array(2 * WREC + 1), _X = new Float64Array(3);
  let sinSig = 0, region = null;
  function imageX(reg, b) {
    let E = reg ? R.Er : R.E;
    if (!(E[0] === E[0])) E = R.Er;
    const en = Math.hypot(E[0], E[1], E[2]);
    if (!(en > 0)) return -1;
    warpPt(R.ch, R.sh, E[0] / en, E[1] / en, E[2] / en, sinSig, Infinity, _w, 0);
    const q = WREC * b;
    if (!(_w[q] > 0)) return -1;
    _X[0] = _w[q + 5] * _w[q + 1]; _X[1] = _w[q + 5] * _w[q + 2]; _X[2] = _w[q + 5] * _w[q + 3];
    return _w[q];
  }
  const Bof = i => { const d = R.dm, w = R.w2; return Q.kh * d[3 * i + 1] + Q.ku * d[3 * i + 2] + Q.kv * (d[3 * i] * w[0] + d[3 * i + 1] * w[1] + d[3 * i + 2] * w[2]); };
  const mk = (kind, i, j) => ({ kind, i, j, lines: [], hash: new Map(), frag: 0, short: 0, dead: false });
  const fams = [];
  if (dof === 2) {
    fams.push(mk('A'));
    for (let i = 0; i < nF; i++) fams.push(mk('B', i));
    for (let i = 0; i < nF; i++) for (let j = i + 1; j < nF; j++) fams.push(mk('C', i, j));
  } else {
    fams.push(mk('F'));
    for (let i = 0; i < nF; i++) fams.push(mk('M', i));
  }
  const nBaked = fams.length;
  const others = (i, j) => { let g = 1; const m = R.m; for (let k = 0; k < nF; k++) if (k !== i && k !== j && m[k] < g) g = m[k]; return g; };
  let nEv = 0, evMax = Infinity;          // 走光路的次数与上限 (不用时钟: 机器忙的时候不该算出不一样的线)
  // F(x) → out[0..1]; 返回这一族 "在定义域里" 的余量 (≥ 0 才算)
  function evalF(fam, x, sel, out) {
    nEv++;
    Kc.setSun(x[0]); Kc.chainD(x[1], x[2]);
    const m = R.m;
    switch (fam.kind) {
      case 'A': quant(false); out[0] = Q.J; out[1] = sel ? Q.Pv : Q.Pu; return R.M;
      case 'B': quant(fam.i === jX); out[0] = m[fam.i]; out[1] = Bof(fam.i); return others(fam.i, -1);
      case 'C': out[0] = m[fam.i]; out[1] = m[fam.j]; return others(fam.i, fam.j);
      case 'DJ': quant(false); out[0] = x[0] - hSig; out[1] = Q.J; return R.M;
      case 'Dm': out[0] = x[0] - hSig; out[1] = m[fam.i]; return others(fam.i, -1);
      case 'F': quant(false); out[0] = x[2] - v0; out[1] = Q.Pu; return R.M;
      case 'M': out[0] = x[2] - v0; out[1] = m[fam.i]; return others(fam.i, -1);
      case 'T1': trunc(false, false); out[0] = x[2] - v0; out[1] = TG.G; return TG.kap > 0 ? R.M : -1;
      case 'TB': quant(false); trunc(false, true); out[0] = TG.G; out[1] = Q.kh * TG.Gh + Q.ku * TG.Gu + Q.kv * TG.Gv; return TG.kap > 0 ? R.M : -1;
      case 'TJ': quant(false); trunc(false, false); out[0] = TG.G; out[1] = Q.J; return TG.kap > 0 ? R.M : -1;
      case 'R': {
        const reg = fam.on === 'm' && fam.i === jX, mg = imageX(reg, fam.b);
        if (!(mg > 0)) { out[0] = out[1] = NaN; return -1; }
        out[0] = gPiece(region.pieces[fam.k], _X[0], _X[1], _X[2]);
        if (fam.on === 'v') { out[1] = out[0]; out[0] = x[2] - v0; return Math.min(R.M, mg); }
        if (fam.on === 'J') { quant(false); out[1] = Q.J; return Math.min(R.M, mg); }
        out[1] = m[fam.i]; return Math.min(others(fam.i, -1), mg);
      }
      case 'TC': trunc(fam.i === jX, false); out[0] = TG.G; out[1] = m[fam.i]; return TG.kap > 0 ? others(fam.i, -1) : -1;
      default: out[0] = x[0] - hSig; out[1] = x[2] - v0; return R.M;          // 'P'
    }
  }
  const onExit = fam => ((fam.kind === 'B' || fam.kind === 'Dm' || fam.kind === 'M' || fam.kind === 'TC' || (fam.kind === 'R' && fam.on === 'm')) && fam.i === jX) || (fam.kind === 'C' && fam.j === jX);
  // 牛顿 (两个方程三个未知数, 每步取最短的修正). 成功: S.x, S.t (切向), S.mg, S.E (单位晕点方向)
  const S = { x: new Float64Array(3), t: new Float64Array(3), E: new Float64Array(3), mg: 0, dg: false, tv: 1, tvP: Infinity };
  const _f = [0, 0], _fa = [0, 0], _fb = [0, 0], _xp = new Float64Array(3), D0 = [0, 0, 0], D1 = [0, 0, 0];
  // 晕点正好落在太阳或反日点上 (E = ±W) 的量度 sin²∠(E, W). 那里 "太阳–晕点" 大圆不确定, Φ 对任何方向都是零 (c = 0, E_y = 0):
  //   含 Φ 的方程组在这些地方平凡成立, 解出来的不是轮廓线 (像只在 h = ±Σ 时有, 落在灯 / 灯的对跖点这一个点上).
  //   两种情形: 原路返回的光路 (E = −W, 晕面无界的那类) 的回射曲线 —— 二自由度时 J 在它上面也是零, 是方程组的重根线;
  //   掠射反射等于直穿的成立条件面 (E = W 在整张面上成立)
  const onAxis = () => { let E = R.E; if (!(E[0] === E[0])) E = R.Er; const c = R.ch * E[2] - R.sh * E[0]; return E[1] * E[1] + c * c; };
  function solve(fam, x0, probe) {
    const x = S.x; x[0] = x0[0]; x[1] = x0[1]; x[2] = x0[2];
    let sel = 0;
    if (fam.kind === 'A') { Kc.setSun(x[0]); Kc.chainD(x[1], x[2]); quant(false); sel = Q.nv > Q.nu ? 1 : 0; }
    // 导数矩阵 (差分, 6 次光路) 不必每步重算: 沿用上一步的, 收敛慢了 (步长没缩到四分之一) 才重算 —— 线上加密取中点时离解很近, 一次就够
    const d = 1e-6;
    let a = 0, b = 0, c = 0, dt = 0, haveJ = false, prev = Infinity;
    for (let it = 0; it < 24; it++) {
      evalF(fam, x, sel, _f);
      if (!(_f[0] === _f[0] && _f[1] === _f[1])) return false;
      if (!haveJ) {
        for (let k = 0; k < 3; k++) {
          _xp[0] = x[0]; _xp[1] = x[1]; _xp[2] = x[2];
          _xp[k] = x[k] + d; evalF(fam, _xp, sel, _fa); _xp[k] = x[k] - d; evalF(fam, _xp, sel, _fb);
          D0[k] = (_fa[0] - _fb[0]) / (2 * d); D1[k] = (_fa[1] - _fb[1]) / (2 * d);
        }
        a = D0[0] * D0[0] + D0[1] * D0[1] + D0[2] * D0[2]; b = D0[0] * D1[0] + D0[1] * D1[1] + D0[2] * D1[2]; c = D1[0] * D1[0] + D1[1] * D1[1] + D1[2] * D1[2];
        dt = a * c - b * b;
        if (!(dt > 1e-9 * a * c) || !(a > 0) || !(c > 0)) return false;     // 两个梯度平行: 解集是一张面 (退化的边界面, 像缩成一条线), 不是线
        haveJ = true; prev = Infinity;
      }
      const l0 = (c * _f[0] - b * _f[1]) / dt, l1 = (a * _f[1] - b * _f[0]) / dt;
      let n2 = 0;
      for (let k = 0; k < 3; k++) { const dx = -(l0 * D0[k] + l1 * D1[k]); x[k] += dx; n2 += dx * dx; }
      if (n2 > 0.0625 * prev) haveJ = false;
      prev = n2;
      if (!(n2 < 0.01)) return false;
      if (n2 < 1e-20) {
        const tx = D0[1] * D1[2] - D0[2] * D1[1], ty = D0[2] * D1[0] - D0[0] * D1[2], tz = D0[0] * D1[1] - D0[1] * D1[0], tn = Math.hypot(tx, ty, tz);
        if (!(tn > 0)) return false;
        S.t[0] = tx / tn; S.t[1] = ty / tn; S.t[2] = tz / tn;
        S.dg = false; S.tvP = Infinity;
        if (probe) {
          const an = Math.sqrt(a), cn = Math.sqrt(c), e = 0.005;
          let px = (D0[1] * S.t[2] - D0[2] * S.t[1]) / an, py = (D0[2] * S.t[0] - D0[0] * S.t[2]) / an, pz = (D0[0] * S.t[1] - D0[1] * S.t[0]) / an;
          _xp[0] = x[0] + e * px; _xp[1] = x[1] + e * py; _xp[2] = x[2] + e * pz;
          evalF(fam, _xp, sel, _fa);
          const l = _fa[0] / a; _xp[0] -= l * D0[0]; _xp[1] -= l * D0[1]; _xp[2] -= l * D0[2];
          evalF(fam, _xp, sel, _fa);
          S.dg = Math.abs(_fa[1]) < 1e-6 * cn * e;
          // 解正好在 E = ±W 上: 是整张面都这样 (退化面), 还是只是一条线 (回射曲线)? 在第一个方程的面内朝两个互相垂直的方向各挪一步再看.
          //   (上面那个探测方向取自切向, 而重根线上切向是噪声, 可能正好沿着线走, 分不出来.)
          //   回射曲线旁边, 面内 E 离开 −W 是二阶的 (挪 0.05 弧度, sin² 约 1e-9); 退化面上是严格的零 (1e-20 以下)
          evalF(fam, x, sel, _f);
          if (onAxis() < 1e-8) {
            const k = Math.abs(D0[0]) <= Math.abs(D0[1]) && Math.abs(D0[0]) <= Math.abs(D0[2]) ? 0 : Math.abs(D0[1]) <= Math.abs(D0[2]) ? 1 : 2;
            let p1x = k === 0 ? 0 : k === 1 ? D0[2] : -D0[1], p1y = k === 0 ? -D0[2] : k === 1 ? 0 : D0[0], p1z = k === 0 ? D0[1] : k === 1 ? -D0[0] : 0;      // D0 × ê_k
            const n1 = Math.hypot(p1x, p1y, p1z); p1x /= n1; p1y /= n1; p1z /= n1;
            const p2x = (D0[1] * p1z - D0[2] * p1y) / an, p2y = (D0[2] * p1x - D0[0] * p1z) / an, p2z = (D0[0] * p1y - D0[1] * p1x) / an, e2 = 0.05;
            let mx = 0;
            for (let q = 0; q < 2; q++) {
              _xp[0] = x[0] + e2 * (q ? p2x : p1x); _xp[1] = x[1] + e2 * (q ? p2y : p1y); _xp[2] = x[2] + e2 * (q ? p2z : p1z);
              for (let r = 0; r < 2; r++) { evalF(fam, _xp, sel, _fa); const l2 = _fa[0] / a; _xp[0] -= l2 * D0[0]; _xp[1] -= l2 * D0[1]; _xp[2] -= l2 * D0[2]; }      // 投回第一个方程的面上 (两步)
              evalF(fam, _xp, sel, _fa);
              const t = onAxis(); if (!(t <= mx)) mx = t;
            }
            S.tvP = mx;
          }
        }
        S.mg = evalF(fam, x, sel, _f);
        S.tv = onAxis();
        let E = onExit(fam) ? R.Er : R.E;
        if (!(E[0] === E[0])) E = R.Er;          // 线上出射条件也恰好取等、舍入到了外面: 用出射面上的正则形式 (在面上两者相等)
        const en = Math.hypot(E[0], E[1], E[2]);
        if (!(en > 0)) return false;
        S.E[0] = E[0] / en; S.E[1] = E[1] / en; S.E[2] = E[2] / en;
        return true;
      }
    }
    return false;
  }
  // 空间哈希 (每族): 一个点是不是已经在追过的线上
  const CS = 1 * DEG, NCS = Math.round(TWO / CS);
  const hkey = (ih, iu, iv) => (ih * 512 + iu) * 512 + iv;
  const hput = (fam, x) => { const k = hkey(Math.floor((x[0] + Math.PI / 2) / CS), Math.floor(mod2(x[1]) / CS) % NCS, Math.floor(mod2(x[2]) / CS) % NCS); let a = fam.hash.get(k); if (!a) fam.hash.set(k, a = []); a.push(x[0], mod2(x[1]), mod2(x[2])); };
  const pd = d => { d = Math.abs(d) % TWO; return d > Math.PI ? TWO - d : d; };
  function nearTraced(fam, x, r) {
    const ih = Math.floor((x[0] + Math.PI / 2) / CS), u = mod2(x[1]), v = mod2(x[2]), iu = Math.floor(u / CS) % NCS, iv = Math.floor(v / CS) % NCS;
    for (let a = -1; a <= 1; a++) for (let b = -1; b <= 1; b++) for (let c = -1; c <= 1; c++) {
      const arr = fam.hash.get(hkey(ih + a, (iu + b + NCS) % NCS, (iv + c + NCS) % NCS)); if (!arr) continue;
      for (let i = 0; i < arr.length; i += 3) if (Math.hypot(arr[i] - x[0], pd(arr[i + 1] - u), pd(arr[i + 2] - v)) < r) return true;
    }
    return false;
  }
  // 从一个种子沿切向一步步走 (预测 → 牛顿校正), 两个方向; 出定义域就把步长对半减, 逼到边上为止
  // 区域切线在三维里的点 (evalF 刚算过的那个像)
  const img3 = (fam, x, o) => { evalF(fam, x, false, _o3); o[0] = _X[0]; o[1] = _X[1]; o[2] = _X[2]; return o; };
  const _o3 = new Float64Array(2);
  function trace(fam, seed, seedT, seedE) {
    const HMAX = 89.9 * DEG, parts = [];
    let closed = false;
    // 区域切线也在三维里看: 焦散面 (二自由度 J = 0) 在参数空间里跨过自己的折痕 (晕面的尖棱) 时, 三维的像沿原路折回来,
    //   参数空间里却一直往前走 —— 只看参数会在同一段弧上来回描几百遍. 三维里回到种子 (不管走向) 就算走完了: 停下, 也不往另一头追,
    //   但不连回种子 (只是路过种子旁边的话, 连回去会画出一条弦). 种子贴着眼睛时不算 (所有的线都收向眼睛, 路过眼睛不是绕回来).
    //   只对二自由度的面: 一自由度的晕面在尖棱处也折回, 线过尖棱掉头后贴着来路走, 会被误判成绕回来 (参数空间里的闭合够用;
    //   板晶 1-3-2 小球切出十几米长的线是真的: 那一带晕面被拉得很长, 逐点验过);
    //   掉头就停不行: 晕面上有 "捏点", 参数走一段像停在一点不动, 过了捏点线还要接着走
    const isR = fam.kind === 'R' && fam.on !== 'v', s3 = isR ? img3(fam, seed, [0, 0, 0]) : null, p3 = [0, 0, 0], c3 = [0, 0, 0], s3n = isR ? Math.hypot(s3[0], s3[1], s3[2]) : 0;
    //   判据: 这一步 (三维里的一段) 从种子旁边擦过 (步长取得粗, 落点未必刚好在种子上), 而且与种子处第一步的走向平行 (正反都算;
    //   晕面在三维里自己穿过自己的地方, 线路过种子但走向不同, 那不算)
    let back3 = false, t3ok = false;
    const t3 = [0, 0, 0];
    for (const dir of [1, -1]) {
      if (closed) break;
      const X = [], Es = [];
      let x = [seed[0], seed[1], seed[2]], t = [seedT[0] * dir, seedT[1] * dir, seedT[2] * dir], ds = STEP;
      if (isR) { p3[0] = s3[0]; p3[1] = s3[1]; p3[2] = s3[2]; }
      for (let step = 0; step < 8000; step++) {
        const xp = [x[0] + ds * t[0], x[1] + ds * t[1], x[2] + ds * t[2]];
        let ok = Math.abs(xp[0]) < HMAX && solve(fam, xp) && S.mg >= MG;
        if (ok) {
          const dx = Math.hypot(S.x[0] - xp[0], S.x[1] - xp[1], S.x[2] - xp[2]);
          let dot = S.t[0] * t[0] + S.t[1] * t[1] + S.t[2] * t[2];
          if (dot < 0) { S.t[0] = -S.t[0]; S.t[1] = -S.t[1]; S.t[2] = -S.t[2]; dot = -dot; }
          ok = dx < 0.5 * ds && dot > 0.7;
        }
        if (!ok) { ds *= 0.5; if (ds < 2e-6) break; continue; }
        x = [S.x[0], S.x[1], S.x[2]]; t = [S.t[0], S.t[1], S.t[2]];
        X.push(x[0], x[1], x[2]); Es.push(S.E[0], S.E[1], S.E[2]); hput(fam, x);
        // 回到种子: 离得近, 而且走向相同 (细长的闭合线上, 对边离种子也很近, 但走向相反 —— 那不算)
        if (step > 6 && Math.hypot(x[0] - seed[0], pd(x[1] - seed[1]), pd(x[2] - seed[2])) < 0.75 * ds && (t[0] * seedT[0] + t[1] * seedT[1] + t[2] * seedT[2]) * dir > 0.5) { closed = true; break; }
        if (isR) {
          img3(fam, x, c3);
          const sx = c3[0] - p3[0], sy = c3[1] - p3[1], sz = c3[2] - p3[2], st = Math.hypot(sx, sy, sz);
          if (st > 0 && !t3ok) { t3[0] = sx / st; t3[1] = sy / st; t3[2] = sz / st; t3ok = true; }
          if (X.length > 18 && st > 0 && t3ok) {
            const ax = s3[0] - p3[0], ay = s3[1] - p3[1], az = s3[2] - p3[2], u = Math.max(0, Math.min(1, (ax * sx + ay * sy + az * sz) / (st * st)));
            const d = Math.hypot(ax - u * sx, ay - u * sy, az - u * sz);
            if (d < 0.15 * st && d < 0.3 * s3n && Math.abs(sx * t3[0] + sy * t3[1] + sz * t3[2]) > 0.8 * st) { closed = back3 = true; break; }
          }
          p3[0] = c3[0]; p3[1] = c3[1]; p3[2] = c3[2];
        }
        ds = Math.min(STEP, ds * 2);
      }
      parts.push({ X, Es });
    }
    const X = [], Es = [], bk = parts[1];
    if (bk) for (let i = bk.X.length / 3 - 1; i >= 0; i--) { X.push(bk.X[3 * i], bk.X[3 * i + 1], bk.X[3 * i + 2]); Es.push(bk.Es[3 * i], bk.Es[3 * i + 1], bk.Es[3 * i + 2]); }
    X.push(seed[0], seed[1], seed[2]); Es.push(seedE[0], seedE[1], seedE[2]); hput(fam, seed);
    for (const q of parts[0].X) X.push(q);
    for (const q of parts[0].Es) Es.push(q);
    if (closed && !back3) { X.push(X[0], X[1], X[2]); Es.push(Es[0], Es[1], Es[2]); }
    fam.lines.push({ X: Float64Array.from(X), E: Float64Array.from(Es), closed });
  }
  const usesPhi = fam => fam.kind === 'A' || fam.kind === 'B' || fam.kind === 'TB';
  const ctr = new Float64Array(3), MG = -1e-12;      // 余量的容差: 线上另一个成立条件也恰好取等时 (三个条件同时为零), 它的值是 ±1e-17 的舍入噪声, 不该把线切碎
  let timedOut = false, bakeOut = false;      // 超出工作量上限 (线可能不全): 只算一次的那部分 / 这一次换灯
  // 格心出发解一次; 解没跑出这一格太远、又不在已追过的线上 → 追
  // 返回 false: 牛顿没收敛或跑出了格子 (种子不好, 细分了再试也许能找到); true: 找到了 / 已经追过 / 解在定义域外 / 这族不要
  const tryAt = (fam, h, u, v, ch, cu, cv) => {
    if (fam.dead) return true;
    if (nEv > evMax) { timedOut = true; return true; }
    ctr[0] = h; ctr[1] = u; ctr[2] = v;
    if (!solve(fam, ctr, fam.kind !== 'P' && fam.kind !== 'T1' && fam.kind !== 'F' && fam.kind !== 'M' && fam.kind !== 'R')) return false;
    if (Math.abs(S.x[0] - h) > 1.5 * ch || Math.abs(S.x[1] - u) > 1.5 * cu || Math.abs(S.x[2] - v) > 1.5 * cv) return false;
    if (!(S.mg >= MG)) return true;
    if (nearTraced(fam, S.x, STEP)) return true;
    // 解集该是一条线. 是一张面 (退化的边界面: 整张面的像缩成一条线, 两个方程在面上处处成立) 的话, 沿面内垂直于切向的方向挪一点,
    //   投回第一个方程, 第二个方程仍然是零 —— 这种 "线" 追起来满面乱走, 不要
    if (usesPhi(fam) && S.tv < 1e-8) { if (S.tvP < 1e-14 && ++fam.frag > 2) fam.dead = true; return true; }
    if (S.dg) { if (++fam.frag > 2) fam.dead = true; return true; }
    trace(fam, [S.x[0], S.x[1], S.x[2]], [S.t[0], S.t[1], S.t[2]], [S.E[0], S.E[1], S.E[2]]);
    // 一族里尽是追几步就断的碎线: 这条 "线" 上还有别的成立条件也恰好取等 (三个条件同时为零的退化线, 像缩成灯这一点) → 这族不再找
    if (fam.lines[fam.lines.length - 1].X.length < 36 && ++fam.short > 24) fam.dead = true;
    return true;
  };
  let gE = null, gBits = null, gSg = null, gF = null, gN = null, gNear = null;
  const cellsJ = [], cellsM = [];      // 二自由度: J / m_i 在其中变号的格子 (区域切线每换一次灯在这些格子里找种子)      // 网格上的 (E_x, E_z) (16 位定点): 截断边每换一次灯找种子用
  // 有效格点及其相邻一格 (三个方向各扩一格): 截断边只在这里找
  function nearValid(bits, vBit, NHg, NU, NV) {
    const n = NHg * NU * NV, A = new Uint8Array(n), B = new Uint8Array(n);
    for (let i = 0; i < n; i++) A[i] = bits[i] & vBit ? 1 : 0;
    if (NV > 1) { for (let r = 0; r < n; r += NV) for (let c = 0; c < NV; c++) B[r + c] = A[r + c] | A[r + (c + 1) % NV] | A[r + (c + NV - 1) % NV]; } else B.set(A);
    for (let a = 0; a < NHg; a++) for (let b = 0; b < NU; b++) { const r = (a * NU + b) * NV, r1 = (a * NU + (b + 1) % NU) * NV, r2 = (a * NU + (b + NU - 1) % NU) * NV; for (let c = 0; c < NV; c++) A[r + c] = B[r + c] | B[r1 + c] | B[r2 + c]; }
    const nUV = NU * NV;
    for (let i = 0; i < n; i++) B[i] = A[i] | (i >= nUV ? A[i - nUV] : 0) | (i + nUV < n ? A[i + nUV] : 0);
    return B;
  }
  let lamped = false;
  let baked = false, degenerate = false;      // degenerate: 晕点不随自由角动 (平行的两个面穿过去之类), 或二自由度的 J 处处为零 (降自由度) → 没有轮廓可画
  function bake() {
    if (baked) return;
    baked = true;
    evMax = nEv + (opts.bakeEv || 4e6);          // 正常的光路 0.03–0.8 百万次
    if (dof === 2) {
      // 粗网格上各量的正负号 → 相邻八个格点里变号的格子是候选
      const NHg = 72, NU = 144, NV = 144, hN = a => -Math.PI / 2 + Math.PI * (a + 0.5) / NHg, bV = 3 + 2 * nF, bT = bV + 1;
      const bits = new Uint32Array(NHg * NU * NV);
      let mxJ = 0;
      gE = new Int16Array(3 * NHg * NU * NV); gBits = bits; gN = [NHg, NU, NV];
      for (let a = 0; a < NHg; a++) {
        Kc.setSun(hN(a));
        for (let b = 0; b < NU; b++) for (let c = 0; c < NV; c++) {
          Kc.chainD(TWO * b / NU, TWO * c / NV);
          let w = 0; const m = R.m;
          { let E = R.E, en = Math.hypot(E[0], E[1], E[2]); if (!(en > 0)) { E = R.Er; en = Math.hypot(E[0], E[1], E[2]); }
            const o = 3 * ((a * NU + b) * NV + c); if (en > 0) { gE[o] = Math.round(32767 * E[0] / en); gE[o + 1] = Math.round(32767 * E[1] / en); gE[o + 2] = Math.round(32767 * E[2] / en); } else gE[o] = -32768; }
          for (let i = 0; i < nF; i++) if (m[i] > 0) w |= 1 << (3 + i);
          if (R.M > 0) w |= 1 << bV;
          quant(false);
          if (R.M > 0 && Math.abs(Q.J) > mxJ) mxJ = Math.abs(Q.J);
          if (Q.J === Q.J && Q.Pu === Q.Pu) { w |= 1 << bT; if (Q.J > 0) w |= 1; if (Q.Pu > 0) w |= 2; if (Q.Pv > 0) w |= 4; for (let i = 0; i < jX; i++) if (Bof(i) > 0) w |= 1 << (3 + nF + i); }
          quant(true); if (Bof(jX) > 0) w |= 1 << (3 + nF + jX);
          bits[(a * NU + b) * NV + c] = w;
        }
      }
      if (!(mxJ > 1e-8)) { degenerate = true; return; }
      gNear = nearValid(bits, 1 << bV, NHg, NU, NV);
      const cellH = Math.PI / NHg, cellU = TWO / NU, cellV = TWO / NV;
      for (let i = 0; i < nF; i++) cellsM.push([]);
      for (let a = 0; a + 1 < NHg; a++) for (let b = 0; b < NU; b++) for (let c = 0; c < NV; c++) {
        const b1 = (b + 1) % NU, c1 = (c + 1) % NV;
        let orA = 0, andA = -1, orV = 0, andV = -1, nv = 0, orT = 0, andT = -1, nt = 0;
        for (let k = 0; k < 8; k++) {
          const w = bits[((a + (k & 1)) * NU + (k & 2 ? b1 : b)) * NV + (k & 4 ? c1 : c)];
          orA |= w; andA &= w;
          if (w >>> bV & 1) { orV |= w; andV &= w; nv++; }
          if (w >>> bT & 1) { orT |= w; andT &= w; nt++; }
        }
        const chA = orA & ~andA, chV = nv >= 2 ? orV & ~andV : 0, chT = nt >= 2 ? orT & ~andT : 0;
        const cell = (a * NU + b) * NV + c;
        if (chV & 1) cellsJ.push(cell);
        if (nv >= 1 || gNear[cell]) for (let i = 0; i < nF; i++) if (chA & (1 << (3 + i))) cellsM[i].push(cell);
        const at = fam => tryAt(fam, hN(a) + cellH / 2, cellU * (b + 0.5), cellV * (c + 0.5), cellH, cellU, cellV);
        if ((chV & 7) === 7) at(fams[0]);
        for (let q = 1; q < nBaked; q++) {
          const fam = fams[q];
          if (fam.kind === 'B') { const bm = 1 << (3 + fam.i), bb = 1 << (3 + nF + fam.i); if (fam.i === jX ? (chA & bm) && (chA & bb) : (chT & bm) && (chT & bb)) at(fam); }
          else if ((chA & (1 << (3 + fam.i))) && (chA & (1 << (3 + fam.j)))) at(fam);
        }
      }
    } else {
      // 一自由度: (h, u) 网格. 折叠线 = 有效格点间 Φ 变号; 末端点轨迹 = m_i 变号
      const NHg = 360, NU = 720, hN = a => -Math.PI / 2 + Math.PI * (a + 0.5) / NHg, cellH = Math.PI / NHg, cellU = TWO / NU;
      const bits = new Uint16Array(NHg * NU);
      gE = new Int16Array(3 * NHg * NU); gBits = bits; gN = [NHg, NU, 1];
      let mxP = 0, mxU = 0;                // Φ 在整个有效区上只剩舍入噪声 (天球映射与转轴对易的退化光路) → 没有折叠线, 不追
      for (let a = 0; a < NHg; a++) {
        Kc.setSun(hN(a));
        for (let b = 0; b < NU; b++) {
          Kc.chainD(TWO * b / NU, v0);
          let w = 0; const m = R.m;
          { let E = R.E, en = Math.hypot(E[0], E[1], E[2]); if (!(en > 0)) { E = R.Er; en = Math.hypot(E[0], E[1], E[2]); }
            const o = 3 * (a * NU + b); if (en > 0) { gE[o] = Math.round(32767 * E[0] / en); gE[o + 1] = Math.round(32767 * E[1] / en); gE[o + 2] = Math.round(32767 * E[2] / en); } else gE[o] = -32768; }
          for (let i = 0; i < nF; i++) if (m[i] > 0) w |= 1 << (2 + i);
          if (R.M > 0) { w |= 1; quant(false); if (Q.Pu > 0) w |= 2; const ap = Math.abs(Q.Pu); if (ap > mxP) mxP = ap; if (Q.nu > mxU) mxU = Q.nu; }
          bits[a * NU + b] = w;
        }
      }
      if (!(mxU > 1e-8)) { degenerate = true; return; }
      gNear = nearValid(bits, 1, NHg, NU, 1);
      for (let a = 0; a + 1 < NHg; a++) for (let b = 0; b < NU; b++) {
        const b1 = (b + 1) % NU;
        let or = 0, and = 0xffff, orV = 0, andV = 0xffff, nv = 0;
        for (const w of [bits[a * NU + b], bits[a * NU + b1], bits[(a + 1) * NU + b], bits[(a + 1) * NU + b1]]) { or |= w; and &= w; if (w & 1) { orV |= w; andV &= w; nv++; } }
        const ch = or & ~and;
        if (mxP > 1e-9 && nv >= 2 && ((orV & ~andV) & 2)) tryAt(fams[0], hN(a) + cellH / 2, cellU * (b + 0.5), v0, cellH, cellU, 1);
        for (let i = 0; i < nF; i++) if (ch & (1 << (2 + i))) tryAt(fams[1 + i], hN(a) + cellH / 2, cellU * (b + 0.5), v0, cellH, cellU, 1);
      }
    }
  }
  // h = Σ 上的线 (每换一次灯都重追: 条件里多了 h = Σ)
  function lampParallel() {
    fams.length = nBaked;
    if (dof === 2) {
      fams.push(mk('DJ'));
      for (let i = 0; i < nF; i++) fams.push(mk('Dm', i));
      const NG = 288, cu = TWO / NG, b2 = new Uint8Array(NG * NG);
      Kc.setSun(hSig);
      for (let b = 0; b < NG; b++) for (let c = 0; c < NG; c++) { Kc.chainD(cu * b, cu * c); let w = 0; for (let i = 0; i < nF && i < 6; i++) if (R.m[i] > 0) w |= 1 << i; if (R.M > 0) { w |= 64; quant(false); if (Q.J > 0) w |= 128; } b2[b * NG + c] = w; }
      for (let b = 0; b < NG; b++) for (let c = 0; c < NG; c++) {
        let or = 0, and = 255, orV = 0, andV = 255, nv = 0;
        for (const x of [b2[b * NG + c], b2[((b + 1) % NG) * NG + c], b2[b * NG + (c + 1) % NG], b2[((b + 1) % NG) * NG + (c + 1) % NG]]) { or |= x; and &= x; if (x & 64) { orV |= x; andV &= x; nv++; } }
        if (nv >= 2 && ((orV & ~andV) & 128)) tryAt(fams[nBaked], hSig, cu * (b + 0.5), cu * (c + 0.5), 1, cu, cu);
        for (let i = 0; i < nF && i < 6; i++) if ((or & ~and) & (1 << i)) tryAt(fams[nBaked + 1 + i], hSig, cu * (b + 0.5), cu * (c + 0.5), 1, cu, cu);
      }
    } else {
      const fam = mk('P'); fams.push(fam);
      const N = 1440, cu = TWO / N;
      Kc.setSun(hSig);
      for (let b = 0; b < N; b++) { Kc.chainD(cu * b, v0); if (R.M > 0) tryAt(fam, hSig, cu * b, v0, 1, cu, 1); }
    }
  }
  // 截断边 (每换一次灯都重追; 离灯 τm, 同引擎的晕面网格). 被截断的那块在参数空间里可以很薄 (只有无界的晕面才碰得到截断球: 远处的晶体看灯和看眼
  //   几乎是同一个方向, 都挤在回射线 E ≈ −W 附近), 所以不在固定网格上看正负号, 而是逐列 (u, v) 沿 h 找 G < 0 的区间:
  //   1) 预筛 (不走光路): 用存好的 E, 只让 h 在这一格里变 (G 对 h 的剧烈变化都在 κ = (aL − sin h)/E_z 里, E 本身变得慢), 每格 9 个点;
  //   2) 对筛出的区间用真的光路把两头的根二分出来 (截断面上的点), 记下它有效与否、各成立条件的正负、J 与折叠函数 k̃·∇G 的值;
  //   3) 相邻两列的根比一比: J 变号 → 截断面与焦散面的交线 (TJ); 有效性不同 → 与那个成立条件面的交线 (TC);
  //      折叠函数变号 → 截断面上的折叠 (TB, 只在全画时: 它是整块体的轮廓, 不属于哪一张晕面).
  function lampTrunc(tauMax, want) {
    tauM = tauMax; qT = 1 / tauMax; aL = qT * Math.sin(hSig);
    if (!gE || !(tauMax > 1.001) || !(tauMax < 1e6)) return;
    const NHg = gN[0], NU = gN[1], NV = gN[2], nUV = NU * NV, dH = Math.PI / NHg, hN = a => -Math.PI / 2 + dH * (a + 0.5);
    const I = 1 / 32767, cMax = -Math.sqrt(1 - qT * qT) + 0.75 * dH, SUB = 8, sub = dH / SUB, cellU = TWO / NU, cellV = TWO / NV;
    // τ = 1/|P|, |P| ≥ |1 − κ| ⟹ 像比 τm 远只在 κ ∈ (1 − qT, 1 + qT) 里可能; 也只在 W·E < −√(1 − qT²) 时可能 (|P|² = 1 + 2κ W·E + κ² ≥ 1 − (W·E)²)
    const kLo = 1 - qT, kHi = 1 + qT;
    if (!gSg) { gSg = new Uint8Array(nUV); gF = new Float32Array(4 * nUV); }
    const open = gSg, st = gF; open.fill(0);                 // st[4k..]: 这一列当前区间的 hLo, hHi
    const runs = [];                                          // [列, hLo, hHi] …
    const sp = new Float64Array(SUB + 1), cp = new Float64Array(SUB + 1), hp = new Float64Array(SUB + 1);
    for (let a = 0; a < NHg; a++) {
      const h0 = hN(a), sLo = Math.sin(h0 - dH / 2), sHi = Math.sin(h0 + dH / 2), chA = Math.cos(h0), shA = Math.sin(h0);
      for (let j = 0; j <= SUB; j++) { hp[j] = h0 + sub * (j - SUB / 2); sp[j] = Math.sin(hp[j]); cp[j] = Math.cos(hp[j]); }
      for (let k = 0, i = a * nUV; k < nUV; k++, i++) {
        const ex = gE[3 * i];
        let any = false;
        if (gNear[i] && ex !== -32768) {
          const Ex = ex * I, Ez = gE[3 * i + 2] * I, den = Ez;
          if (den !== 0 && chA * Ex + shA * Ez < cMax) {
            const k1 = (aL - sLo) / den, k2 = (aL - sHi) / den;
            if ((k1 > k2 ? k1 : k2) > kLo && (k1 < k2 ? k1 : k2) < kHi) {
              for (let j = 0; j <= SUB; j++) {
                const kap = (aL - sp[j]) / den;
                if (!(kap > 0) || !(1 + 2 * kap * (cp[j] * Ex + sp[j] * Ez) + kap * kap - qT * qT < 0)) continue;
                if (!open[k]) { open[k] = 1; st[4 * k] = hp[j]; }
                st[4 * k + 1] = hp[j]; any = true;
              }
            }
          }
        }
        if (open[k] && !any) { open[k] = 0; runs.push(k, st[4 * k], st[4 * k + 1]); }
      }
    }
    for (let k = 0; k < nUV; k++) if (open[k]) runs.push(k, st[4 * k], st[4 * k + 1]);
    if (!runs.length) return;
    const mkT = (kind, on, i) => { const f = mk(kind, i); f.on = on; fams.push(f); return f; };
    if (dof === 1) {
      if (!want.T1) return;
      const fam = mkT('T1', 'v');
      for (let r = 0; r < runs.length; r += 3) { const u = cellU * runs[r]; tryAt(fam, runs[r + 1], u, v0, dH, cellU, 1); tryAt(fam, runs[r + 2], u, v0, dH, cellU, 1); }
      return;
    }
    const famB = want.TB ? mkT('TB', 'f') : null, famJ = want.TJ ? mkT('TJ', 'J') : null, famC = [];
    for (let i = 0; i < nF; i++) famC.push(want.TC(i) ? mkT('TC', 'm', i) : null);
    if (!famB && !famJ && !famC.some(f => f)) return;
    // 真的光路: G (κ ≤ 0 → NaN)
    const Gat = (h, u, v) => { Kc.setSun(h); Kc.chainD(u, v); trunc(false, false); return TG.kap > 0 ? TG.G : NaN; };
    // 从预筛给的区间端点 hEnd 出发 (dir = −1: 下端, +1: 上端), 把 G = 0 的根夹出来
    const rootOf = (hEnd, dir, u, v) => {
      let hin = NaN, hout = NaN;
      for (let j = 0, d = sub; j < 4 && !(hin === hin && hout === hout); j++, d *= 2) {
        if (!(hin === hin)) { const h = hEnd - dir * d; if (Gat(h, u, v) < 0) hin = h; }
        if (!(hout === hout)) { const h = hEnd + dir * d, g = Gat(h, u, v); if (g > 0) hout = h; else if (!(g === g)) break; }
      }
      if (!(hin === hin && hout === hout)) return null;
      for (let it = 0; it < 7; it++) { const hm = 0.5 * (hin + hout), g = Gat(hm, u, v); if (g < 0) hin = hm; else if (g >= 0) hout = hm; else return null; }
      const h = 0.5 * (hin + hout);
      Kc.setSun(h); Kc.chainD(u, v); quant(false); trunc(false, !!famB);
      let mb = 0; for (let i = 0; i < nF; i++) if (R.m[i] > 0) mb |= 1 << i;
      return { h, u, v, ok: R.M > 0, mb, J: Q.J, f: famB ? Q.kh * TG.Gh + Q.ku * TG.Gu + Q.kv * TG.Gv : 0 };
    };
    const col = new Map();                                    // 列 → [{ hLo, hHi, lo, hi }]
    for (let r = 0; r < runs.length; r += 3) {
      const k = runs[r], u = cellU * Math.floor(k / NV), v = cellV * (k % NV);
      const run = { hLo: runs[r + 1], hHi: runs[r + 2], lo: rootOf(runs[r + 1], -1, u, v), hi: rootOf(runs[r + 2], 1, u, v) };
      if (!run.lo && !run.hi) continue;
      let l = col.get(k); if (!l) col.set(k, l = []); l.push(run);
    }
    const seed = (fam, p) => tryAt(fam, p.h, p.u, p.v, dH, cellU, cellV);
    const seedC = (p, mask) => { for (let i = 0; i < nF; i++) if ((mask & (1 << i)) && famC[i]) seed(famC[i], p); };
    const all = (1 << nF) - 1;
    const both = (A, B) => { if (famB && A.f * B.f < 0) seed(famB, A); if (famJ && A.J * B.J < 0) seed(famJ, A); };
    const pair = (A, B) => {                                  // 两列里同一层的根
      if (A && B) { if (A.ok && B.ok) both(A, B); else if (A.ok !== B.ok) seedC(A.ok ? A : B, A.mb ^ B.mb); }
      else if (A ? A.ok : B && B.ok) seedC(A || B, all);
    };
    for (const [k, list] of col) {
      const b = Math.floor(k / NV), c = k % NV, nb = [((b + 1) % NU) * NV + c, b * NV + (c + 1) % NV];
      for (const A of list) {
        if (!A.lo !== !A.hi) seedC(A.lo || A.hi, all);       // 一头夹不出根: 截断面在这里碰到成立条件的面
        for (const kn of nb) {
          const ln = col.get(kn); let hit = false;
          if (ln) for (const B of ln) if (B.hLo <= A.hHi + dH && B.hHi >= A.hLo - dH) { hit = true; pair(A.lo, B.lo); pair(A.hi, B.hi); }
          if (!hit && A.lo && A.hi && A.lo.ok && A.hi.ok) both(A.lo, A.hi);      // 上下两层在这里合拢
        }
      }
    }
  }
  // 区域切线 (每换一次灯都重追): 晕面与区域第 k 块面 g_k = 0 的交线, 两个像各追一支 (b = 0, 1).
  //   种子: 一自由度扫整张 (h, u) 网格; 二自由度只在焦散面 / 选中的边界面穿过的格子里 (bake 记下的 cellsJ / cellsM) 看 g_k 变号.
  //   格点上的 E 取存好的 16 位定点值 (够找种子; 线本身由牛顿解到机器精度)
  let regBuf = null, refCut = false;          // refCut: 细分的次数用完了, 还有格子没细分 (多半在眼睛旁边)
  function lampRegion(want, tauMax) {
    if (!region || !gE) return;
    const Lx = Math.cos(hSig), Lz = Math.sin(hSig), tM = tauMax > 0 ? tauMax : Infinity;
    const NHg = gN[0], NU = gN[1], NV = gN[2], dH = Math.PI / NHg, hN = a => -Math.PI / 2 + dH * (a + 0.5), I = 1 / 32767;
    const cellU = TWO / NU, cellV = TWO / NV, ks = region.mode === 'surf' ? [0] : region.pieces.map((_, k) => k), nK = ks.length, nC = 2 * nK;
    const kF = region.mode === 'surf' ? 1 : 0, nP = region.pieces.length, NO = nC + 2;
    const wv = new Float64Array(2 * WREC + 1);
    // 一个方向 E (太阳高度 h) 的两个像 → out[o + b·nK + t] = 第 t 块面上的 g, out[o + nC + b] = 区域的 f (各块的 max; 面区域只看边界块),
    //   X[ox + 3b ..] = 像的三维位置 (眼为原点, 灯距为 1). 没有这个像: NaN
    const imgG = (h, Ex, Ey, Ez, out, X, o, ox) => {
      warpPt(Math.cos(h), Math.sin(h), Ex, Ey, Ez, sinSig, Infinity, wv, 0);
      for (let b = 0; b < 2; b++) {
        const q = WREC * b, ok = wv[q] > 0, r = wv[q + 5], x = r * wv[q + 1], y = r * wv[q + 2], z = r * wv[q + 3];
        X[ox + 3 * b] = ok ? x : NaN; X[ox + 3 * b + 1] = ok ? y : NaN; X[ox + 3 * b + 2] = ok ? z : NaN;
        for (let t = 0; t < nK; t++) out[o + b * nK + t] = ok ? gPiece(region.pieces[ks[t]], x, y, z) : NaN;
        let f = -Infinity;
        if (ok) for (let k = kF; k < nP; k++) { const g = gPiece(region.pieces[k], x, y, z); if (g > f) f = g; }
        out[o + nC + b] = ok ? f : NaN;
      }
    };
    const none = (out, X, o, ox) => { out.fill(NaN, o, o + NO); X.fill(NaN, ox, ox + 6); };
    // 格点 i (h 在第 a 行): 用烘好的方向
    const gAt = (i, a, out, X, o, ox) => {
      const ex = gE[3 * i];
      if (ex === -32768) { none(out, X, o, ox); return; }
      const Ex = ex * I, Ey = gE[3 * i + 1] * I, Ez = gE[3 * i + 2] * I, en = Math.hypot(Ex, Ey, Ez);
      imgG(hN(a), Ex / en, Ey / en, Ez / en, out, X, o, ox);
    };
    // 任意 (h, u, v): 直接走光路 (细分格子用)
    const gDirect = (h, u, v, out, X, o, ox) => {
      nEv++;
      Kc.setSun(h); Kc.chainD(u, v);
      let E = R.E, en = Math.hypot(E[0], E[1], E[2]);
      if (!(en > 0)) { E = R.Er; en = Math.hypot(E[0], E[1], E[2]); }
      if (!(en > 0)) { none(out, X, o, ox); return; }
      imgG(h, E[0] / en, E[1] / en, E[2] / en, out, X, o, ox);
    };
    const famOf = new Map();
    const fam = (k, b, on, i) => {
      const key = k + '|' + b + '|' + on + '|' + (i ?? '');
      let f = famOf.get(key);
      if (!f) { f = mk('R', i); f.k = k; f.b = b; f.on = on; famOf.set(key, f); fams.push(f); }
      return f;
    };
    // 一个格子的 nQ 个角点 (vals: 每点 NO 个数, X: 每点 6 个数): 某块面的 g 在角点间变号 → seed(t);
    //   不变号, 但 |g| 的最小值不到角点像的三维跨度的两倍, 且整个格子的像不是明摆着在区域外面 → 区域可能从格子中间穿过 (区域比格子的像还细),
    //   返回要细分的块 (第 t 位). g 与 f 都是 1-Lipschitz 的 (region.js), 格子的像在三维里离角点不超过跨度 (取两倍留余地: 像会鼓出去)
    //   截断球外面的也不细分 (离灯的距离同样是 1-Lipschitz 的; 无界的晕面在远处格子的像很大, 不排除就白算);
    //   像比 "最近的角点离眼 + 截断半径" 大好几倍的格子跨在天球映射的极点上 (一个角点在几百万倍灯距外), 也不细分
    //   只有角点全在区域外面时才可能整段漏掉 (区域从角点之间溜过去): 有角点在里面, 区域凸, 某块面就在角点间变号, 第一遍已经找到
    //   (面区域: 把面围住的一侧当作 "里面", 角点全在另一侧或边界块外面才细分)
    const spread = new Float64Array(2), far = new Float64Array(2), near = new Float64Array(2), allOut = [false, false];
    //   near = 离两个奇点 (眼睛、灯) 较近的那个的距离: 天球映射在这两点各收成一个锥尖 (所有的像都收向眼睛 / 灯),
    //   区域的面过这两点附近时 (灯为顶点的光锥正是这样), 那里的格子怎么细分也排除不掉
    //   像比灯距还大的格子也不细分: 那是天球映射拉得很开的地方 (远处 / 极点旁), 细分三层像也还有好几米, 白费
    const SPREAD_MAX = 1;
    const mnT = new Float64Array(nC), fT = new Float64Array(nC);
    // 角点 = V / X 里的第 ix[0..nQ) 个点 (V 每点 NO 个数, X 每点 6 个)
    const exam = (V, X, ix, nQ, seedAt, h, u, v) => {
      for (let b = 0; b < 2; b++) {
        let out = true;
        for (let p = 0; p < nQ && out; p++) {
          const P = ix[p];
          if (X[6 * P + 3 * b] !== X[6 * P + 3 * b]) continue;
          const fo = V[P * NO + nC + b];
          if (kF ? !(V[P * NO + b * nK] > 0 || fo > 0) : !(fo > 0)) out = false;
        }
        allOut[b] = out;
      }
      let need = 0, cand = 0, fail = 0;
      for (let t = 0; t < nC; t++) {
        const b = (t / nK) | 0;
        let pos = 0, neg = 0, mn = Infinity, fMin = Infinity;
        for (let q = 0; q < nQ; q++) {
          const P = ix[q] * NO, g = V[P + t];
          if (g > 0) pos++; else if (g <= 0) neg++; else continue;
          const ag = Math.abs(g); if (ag < mn) mn = ag;
          const f = V[P + nC + b]; if (f < fMin) fMin = f;
        }
        if (pos && neg) { if (!seedAt(t, h, u, v)) { fail |= 1 << t; fT[t] = fMin; } }  // 变号了但牛顿没找到 (格子的像太大, 种子离线太远): 细分了再试
        else if (pos + neg > 1 && allOut[b]) { cand |= 1 << t; mnT[t] = mn; fT[t] = fMin; }
      }
      if (!(cand | fail)) return need;
      cand |= fail;
      // 跨度用角点像的外接长方体的对角线 (不小于两两距离的最大值, 不用算 28 对距离)
      far[0] = far[1] = near[0] = near[1] = NaN;
      const bMask = (cand & ((1 << nK) - 1) ? 1 : 0) | (cand >> nK ? 2 : 0);   // 变号而没找到的也一样: 格子的像明摆着在区域外 / 截断球外就不细分
      for (let b = 0; b < 2; b++) {
        if (!(bMask & (1 << b))) continue;
        let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity, z0 = Infinity, z1 = -Infinity;
        for (let p = 0; p < nQ; p++) {
          const o = 6 * ix[p] + 3 * b, x = X[o];
          if (x !== x) continue;
          const y = X[o + 1], z = X[o + 2];
          if (x < x0) x0 = x; if (x > x1) x1 = x; if (y < y0) y0 = y; if (y > y1) y1 = y; if (z < z0) z0 = z; if (z > z1) z1 = z;
        }
        spread[b] = x1 >= x0 ? Math.sqrt((x1 - x0) ** 2 + (y1 - y0) ** 2 + (z1 - z0) ** 2) : 0; far[b] = NaN;
      }
      for (let t = 0; t < nC; t++) if (cand & (1 << t)) {
        const b = (t / nK) | 0, sp = 2 * spread[b];
        if (!(fail & (1 << t)) && !(mnT[t] <= sp) || fT[t] > sp) continue;
        if (far[b] !== far[b]) {                  // 离灯 / 离眼最近的角点 (要用到才算)
          let tq = Infinity, ne = Infinity;
          for (let p = 0; p < nQ; p++) {
            const o = 6 * ix[p] + 3 * b, x = X[o];
            if (x !== x) continue;
            const dl = Math.hypot(x - Lx, X[o + 1], X[o + 2] - Lz); if (dl - tM < tq) tq = dl - tM;
            const de = Math.min(dl, Math.hypot(x, X[o + 1], X[o + 2])); if (de < ne) ne = de;
          }
          far[b] = tq; near[b] = ne;
        }
        if (!(far[b] > sp) && !(spread[b] > 4 * (near[b] + tM)) && !(spread[b] > SPREAD_MAX)) need |= 1 << t;
      }
      return need;
    };
    // 要细分的格子按 "离奇点的距离 / 像的大小" 由大到小排: 离眼睛、灯都远的先细分; 挨着奇点的 (区域的面过眼睛或灯附近时,
    //   那里的格子一个也排除不掉) 排在最后. 细分走光路的次数有上限 (每换一次灯), 用完就不再细分
    const prio = () => { let m = -1; for (let b = 0; b < 2; b++) if (near[b] === near[b] && far[b] === far[b]) { const r = near[b] / (spread[b] + 1e-12); if (r > m) m = r; } return m; };
    //   像挨着奇点的格子 (离眼睛或灯最近的角点比格子的像还近一半) 只细分一层: 那里的线多半从别的格子追进奇点, 细分三层又最费
    const depthOf = () => { for (let b = 0; b < 2; b++) if (near[b] === near[b] && far[b] === far[b] && near[b] >= 0.5 * spread[b]) return SUBD; return 1; };
    const REF_EV = 4e5;
    let refEnd = Infinity;
    const runLater = (L, stride, go) => {
      const ord = []; for (let k = 0; k < L.length; k += stride) ord.push(k);
      ord.sort((x, y) => L[y + stride - 1] - L[x + stride - 1]);
      refEnd = nEv + REF_EV;
      for (let j = 0; j < ord.length; j++) { if (nEv > refEnd) { refCut = true; break; } go(ord[j]); }
      refEnd = Infinity;
    };
    // 细分: 格子 [h0, h0+dh] × [u0, u0+du] (× [w0, w0+dv]) 每层对半切, 直接走光路, 至多 SUBD 层 (格子边长到原来的 1/8)
    const SUBD = 3, dim3 = NV > 1, nQ = dim3 ? 8 : 4, nL = dim3 ? 27 : 9;
    const latV = [], latX = [], cV = [];
    //   二自由度: 切线在 J = 0 (或 m_i = 0) 这张面上, 子格里这个量不变号就不看 (面不从子格里过, 那里的 g 变号与切线无关);
    //   onV = 在当前光路状态上算这个量的函数 (一自由度: null)
    const latO = [];
    const refine = (h0, u0, w0, dh, du, dv, depth, seedAt, onV, dMax = SUBD) => {
      if (nEv > evMax) { timedOut = true; return; }
      if (nEv > refEnd) return;
      const L = latV[depth] || (latV[depth] = new Float64Array(27 * NO)), LX = latX[depth] || (latX[depth] = new Float64Array(27 * 6));
      const LO = latO[depth] || (latO[depth] = new Float64Array(27));
      const ixs = cV[depth] || (cV[depth] = new Int32Array(8));
      const nv = dim3 ? 3 : 1;
      for (let a = 0; a < 3; a++) for (let b = 0; b < 3; b++) for (let c = 0; c < nv; c++) {
        const p = (a * 3 + b) * nv + c;
        gDirect(h0 + a * dh / 2, u0 + b * du / 2, dim3 ? w0 + c * dv / 2 : v0, L, LX, p * NO, p * 6);
        if (onV) LO[p] = onV();
      }
      for (let a0 = 0; a0 < 2; a0++) for (let b0 = 0; b0 < 2; b0++) for (let c0 = 0; c0 < (dim3 ? 2 : 1); c0++) {
        for (let q = 0; q < nQ; q++) ixs[q] = ((a0 + (q & 1)) * 3 + b0 + ((q >> 1) & 1)) * nv + (dim3 ? c0 + ((q >> 2) & 1) : 0);
        if (onV) { let ps = 0, ng = 0; for (let q = 0; q < nQ; q++) { const o = LO[ixs[q]]; if (o > 0) ps++; else if (o <= 0) ng++; } if (!(ps && ng)) continue; }
        const hc = h0 + (a0 + 0.5) * dh / 2, uc = u0 + (b0 + 0.5) * du / 2, vc = dim3 ? w0 + (c0 + 0.5) * dv / 2 : v0;
        const need = exam(L, LX, ixs, nQ, seedAt, hc, uc, vc);
        if (need && depth + 1 < dMax) refine(h0 + a0 * dh / 2, u0 + b0 * du / 2, w0 + c0 * dv / 2, dh / 2, du / 2, dv / 2, depth + 1, seedAt, onV, dMax);
      }
    };
    // 第一遍追出来的线经过的格子 (各方向扩一格): 第二遍这一族在这些格子里不再细分 (要细分的多半就是这条线旁边的格子)
    const occ = new Map();
    const occOf = f => {
      let o = occ.get(f);
      if (!o) { o = new Set(); o.n = 0; occ.set(f, o); }
      for (; o.n < f.lines.length; o.n++) for (let ln = f.lines[o.n], j = 0; j < ln.X.length; j += 3) {      // 第二遍新追出来的线也算进去
        const a = Math.floor((ln.X[j] - hN(0)) / dH), b = Math.floor(mod2(ln.X[j + 1]) / cellU) % NU, c = NV > 1 ? Math.floor(mod2(ln.X[j + 2]) / cellV) % NV : 0;
        for (let da = -1; da <= 1; da++) { const aa = a + da; if (aa < 0 || aa >= NHg) continue;
          for (let db = -1; db <= 1; db++) for (let dc = NV > 1 ? -1 : 0; dc <= (NV > 1 ? 1 : 0); dc++) o.add((aa * NU + (b + db + NU) % NU) * NV + (c + dc + NV) % NV); }
      }
      return o;
    };
    // 要细分的块里去掉这一族的线已经从旁边经过的
    const stillNeed = (mask, cell, famKey) => {
      for (let t = 0; t < nC; t++) if (mask & (1 << t)) { const f = famOf.get(famKey(t)); if (f && f.lines.length && occOf(f).has(cell)) mask &= ~(1 << t); }
      return mask;
    };
    const vals = new Float64Array(8 * NO), Xs = new Float64Array(8 * 6), todo = [], ID8 = Int32Array.of(0, 1, 2, 3, 4, 5, 6, 7);
    if (dof === 1) {
      if (!want.R1) return;
      const nG = NHg * NU;
      if (!regBuf || regBuf.G.length !== NO * nG) regBuf = { G: new Float64Array(NO * nG), GX: new Float64Array(6 * nG) };   // 换灯时重用
      const { G, GX } = regBuf, ix4 = new Int32Array(4);
      for (let a = 0; a < NHg; a++) for (let b = 0; b < NU; b++) {
        const i = a * NU + b;
        if (!gNear[i]) { G.fill(NaN, NO * i, NO * i + NO); GX.fill(NaN, 6 * i, 6 * i + 6); continue; }
        gAt(i, a, G, GX, NO * i, 6 * i);
      }
      const seedAt = (t, h, u) => tryAt(fam(ks[t % nK], (t / nK) | 0, 'v'), h, u, v0, dH, cellU, 1);
      for (let a = 0; a + 1 < NHg; a++) for (let b = 0; b < NU; b++) {
        const b1 = (b + 1) % NU;
        ix4[0] = a * NU + b; ix4[1] = a * NU + b1; ix4[2] = (a + 1) * NU + b; ix4[3] = (a + 1) * NU + b1;
        const need = exam(G, GX, ix4, 4, seedAt, hN(a) + dH / 2, cellU * (b + 0.5), v0);
        if (need) todo.push(a, b, need, depthOf(), prio());
      }
      // 第二遍: 角点上看不出来的细区域 (先让变号的格子把线追完, 再细分其余的)
      const key1 = t => ks[t % nK] + '|' + ((t / nK) | 0) + '|v|';
      runLater(todo, 5, k => { if (stillNeed(todo[k + 2], todo[k] * NU + todo[k + 1], key1)) refine(hN(todo[k]), cellU * todo[k + 1], v0, dH, cellU, 0, 0, seedAt, null, todo[k + 3]); });
      return;
    }
    const seedCells = (list, on, i) => {
      const onV = on === 'J' ? () => { quant(false); return Q.J; } : () => R.m[i];
      const seedAt = (t, h, u, v) => tryAt(fam(ks[t % nK], (t / nK) | 0, on, i), h, u, v, dH, cellU, cellV);
      const later = [];
      for (const cell of list) {
        const a = Math.floor(cell / (NU * NV)), b = Math.floor(cell / NV) % NU, c = cell % NV;
        if (a + 1 >= NHg) continue;
        const b1 = (b + 1) % NU, c1 = (c + 1) % NV;
        for (let q = 0; q < 8; q++) { const ia = a + (q & 1); gAt((ia * NU + (q & 2 ? b1 : b)) * NV + (q & 4 ? c1 : c), ia, vals, Xs, q * NO, q * 6); }
        const need = exam(vals, Xs, ID8, 8, seedAt, hN(a) + dH / 2, cellU * (b + 0.5), cellV * (c + 0.5));
        if (need) later.push(a, b, c, need, depthOf(), prio());
      }
      const key2 = t => ks[t % nK] + '|' + ((t / nK) | 0) + '|' + on + '|' + (i ?? '');
      occ.clear();
      runLater(later, 6, k => { if (stillNeed(later[k + 3], (later[k] * NU + later[k + 1]) * NV + later[k + 2], key2)) refine(hN(later[k]), cellU * later[k + 1], cellV * later[k + 2], dH, cellU, cellV, 0, seedAt, onV, later[k + 4]); });
    };
    if (want.RJ) seedCells(cellsJ, 'J');
    for (let i = 0; i < nF; i++) if (want.RC(i)) seedCells(cellsM[i], 'm', i);
  }
  // 点 (眼为原点, 灯距为 1) 在区域里的余量 (> 0 在里面). 面区域只看边界块; skip = 线自己所在的那块
  function regionMargin(x, y, z, skip) {
    let mg = Infinity;
    for (let k = region.mode === 'surf' ? 1 : 0; k < region.pieces.length; k++) {
      if (k === skip) continue;
      const g = -gPiece(region.pieces[k], x, y, z);
      if (g < mg) mg = g;
    }
    return mg;
  }
  /**
   * 换灯. Sig = 从眼睛看灯的仰角 (弧度); o = { tauMax, surf, region, par }:
   *   tauMax  灯到晶体的最大距离 / 灯距 (网页的「截断距离」, 同引擎的晕面网格与边界线; 不给 = 不截断)
   *   surf    'all' 全画 (默认, 测试用) | 'caustic' 焦散面 | i 第 i 个成立条件的边界面 | 'none' 只要降秩线 A.
   *           二自由度只出这张晕面的线: 焦散面 = A + 它被截断 / 区域切出的边; 边界面 i = B_i + C_ij + 它的截断 / 区域边 (A 总出)
   *   region  { mode: 'vol' | 'surf', pieces } (region.js relPieces: 眼为原点、灯距为单位)
   *   par     要不要 h = Σ 上的线 (D / P; 引擎的平行光弧已经画了, 网页里不要)
   * 返回 [{ cls, i, j, k, b, on, dir: Float32Array, rho: Float32Array }]
   */
  function lamp(Sig, o = {}) {
    if (typeof o === 'number') o = { tauMax: o };
    bake();
    if (degenerate) return [];
    hSig = Sig; sinSig = Math.sin(Sig);
    region = o.region && o.region.pieces && o.region.pieces.length ? o.region : null;
    const surf = o.surf ?? 'all', all = surf === 'all', onSurf = !!(region && region.mode === 'surf');
    const tauMax = o.tauMax > 0 ? o.tauMax : Infinity;
    const want = {
      TB: all && !onSurf, TJ: (all || surf === 'caustic') && !onSurf, TC: i => (all || surf === i) && !onSurf, T1: !onSurf,
      RJ: all || surf === 'caustic', RC: i => all || surf === i, R1: true,
    };
    if (!lamped) { bakeOut = timedOut; lamped = true; }
    timedOut = bakeOut;
    evMax = nEv + (opts.lampEv || 2.5e6);        // 正常 0.02–0.7 百万次
    const sinS = sinSig, out = [], xm = new Float64Array(3);
    fams.length = nBaked;
    if (o.par ?? all) lampParallel();
    if (Number.isFinite(tauMax)) lampTrunc(tauMax, want);
    refCut = false;
    lampRegion(want, tauMax);
    const keepBaked = fam => {
      if (onSurf) return false;                  // 面区域: 与灯无关的线只在面上留下几个点
      if (dof === 1 || all || fam.kind === 'A') return true;
      if (fam.kind === 'B') return surf === fam.i;
      return surf === fam.i || surf === fam.j;   // C
    };
    let nRef = 0;
    for (let fi = 0; fi < fams.length; fi++) {
      const fam = fams[fi];
      if (fi < nBaked && !keepBaked(fam)) continue;
      const flat = fam.kind === 'DJ' || fam.kind === 'Dm' || fam.kind === 'P', isT = fam.kind[0] === 'T', isR = fam.kind === 'R';
      const wr = (h, E0, E1, E2) => {
        const w = new Float64Array(2 * WREC + 1);
        if (flat) { w[0] = 1; w[1] = E0; w[2] = E1; w[3] = E2; w[5] = 0; w[WREC] = -1; }
        else if (isT) {      // 截断边上的像: κ 已知 (一次式), 只有一个, 离灯正好 τm, 离眼 ρ = κ/|P| = κ·τm
          const ch = Math.cos(h), sh = Math.sin(h), kap = (aL - sh) / E2, Px = ch + kap * E0, Py = kap * E1, r = Math.hypot(Px, Py);
          w[0] = w[WREC] = -1;
          if (kap > 0 && r > 1e-12) { const cb = Px / r, sb = Py / r; w[0] = 1; w[1] = E0 * cb + E1 * sb; w[2] = -E0 * sb + E1 * cb; w[3] = E2; w[5] = kap * tauMax; w[6] = 1 / qT; }
        }
        else {
          const ch = Math.cos(h), sh = Math.sin(h);
          warpPt(ch, sh, E0, E1, E2, sinS, Infinity, w, 0); w[2 * WREC] = imgClass(ch, sh, E0, E2, sinS);
          if (isR) w[WREC * (1 - fam.b)] = -1;          // 区域切线只在它那一支的像上
        }
        // 截断 (离灯 τm) 与区域: 不在里面的像算没有 (进出处由下面的 rec 二分到边上)
        for (let b = 0; b < 2; b++) {
          const q = WREC * b;
          if (!(w[q] > 0)) continue;
          const r = w[q + 5];
          if (!isT && !flat) w[q] = Math.min(w[q], tauMax - w[q + 6]);
          if (region && w[q] > 0) { const mg = regionMargin(r * w[q + 1], r * w[q + 2], r * w[q + 3], isR ? fam.k : -1); if (mg < w[q]) w[q] = mg; }
        }
        return w;
      };
      for (const l of fam.lines) {
        const run = [[], []], rho = [[], []];
        // 区域切线缩成一点的 (焦散面的捏点: 一段参数的像是同一个点) 不要
        const pinched = b => { if (!isR) return false; const d = run[b], r = rho[b]; let m = 0; for (let k = 3; k < d.length && m < 1e-6; k += 3) m = Math.max(m, Math.hypot(r[k / 3] * d[k] - r[0] * d[0], r[k / 3] * d[k + 1] - r[0] * d[1], r[k / 3] * d[k + 2] - r[0] * d[2])); return m < 1e-6; };
        const flush = b => { if (run[b].length >= 6 && !pinched(b)) out.push({ cls: fam.kind[0], i: fam.i, j: fam.j, k: fam.k, b: fam.b, on: fam.on, dir: Float32Array.from(run[b]), rho: Float32Array.from(rho[b]) }); run[b] = []; rho[b] = []; };
        const put = w => { for (let b = 0; b < 2; b++) { const o = WREC * b; if (w[o] > 0) { run[b].push(w[o + 1], w[o + 2], w[o + 3]); rho[b].push(w[o + 5]); } else flush(b); } };
        // 相邻两点: 同一支的两个像在天空里离得远、一个有像一个没有、或一个在值域下面一个在上面 → 在线上取中点 (牛顿投回) 再分
        const rec = (xa, wa, xb, wb, depth) => {
          if (depth > 30 || nRef > 400000) return;      // 两个像合并的地方 (开方型) 要二分到很细, 天空里才接得上
          let far = false;
          for (let b = 0; b < 2; b++) { const o = WREC * b; if (wa[o] > 0 && wb[o] > 0) { if (wa[o + 1] * wb[o + 1] + wa[o + 2] * wb[o + 2] + wa[o + 3] * wb[o + 3] < SKY) far = true; } else if ((wa[o] > 0) !== (wb[o] > 0) && depth < 28) far = true; }
          if (!far && !flat && !isT && wa[2 * WREC] * wb[2 * WREC] < 0 && depth < 28) far = true;
          if (!far) return;
          xm[0] = 0.5 * (xa[0] + xb[0]); xm[1] = 0.5 * (xa[1] + xb[1]); xm[2] = 0.5 * (xa[2] + xb[2]);
          const len = Math.hypot(xb[0] - xa[0], xb[1] - xa[1], xb[2] - xa[2]);
          if (!(len > 1e-9) || !solve(fam, xm) || Math.hypot(S.x[0] - xm[0], S.x[1] - xm[1], S.x[2] - xm[2]) > 0.5 * len) return;
          const xc = [S.x[0], S.x[1], S.x[2]], wm = wr(xc[0], S.E[0], S.E[1], S.E[2]);
          nRef++;
          rec(xa, wa, xc, wm, depth + 1); put(wm); rec(xc, wm, xb, wb, depth + 1);
        };
        let px = null, pw = null;
        for (let i = 0; i < l.X.length / 3; i++) {
          const x = [l.X[3 * i], l.X[3 * i + 1], l.X[3 * i + 2]], w = wr(x[0], l.E[3 * i], l.E[3 * i + 1], l.E[3 * i + 2]);
          if (px) rec(px, pw, x, w, 0);
          put(w);
          px = x; pw = w;
        }
        flush(0); flush(1);
      }
    }
    return out;
  }
  return { bake, lamp, fams, get nBaked() { return nBaked; }, get timedOut() { return timedOut; }, get refCut() { return refCut; }, get degenerate() { return degenerate; }, get nEv() { return nEv; }, _dbg: { solve, S, evalF, tryAt, quant, Q } };
}
