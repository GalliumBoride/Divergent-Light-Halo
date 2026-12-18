// 按冰晶的有效区域 (engine/region.js) 裁剪显示列表. 三维与天空视图共用一份显示列表, 所以两边一起变.
//   体积: 晕面网格逐个三角形裁到区域里面 (切口处在棱上二分到区域的面上), 线逐段裁, 采样点 / 标记只留里面的;
//   面:   晕面网格与这张面的交线 = 截面 (这就是看到的晕), 边界线穿过这张面的地方画成点.
// 结果按 (数据对象, 区域) 缓存: 拖灯时网格换了才重算, 只改显示开关不重算.
import { gPiece } from '../engine/region.js';

export function makeClipper(reg) {
  const P = reg.pieces, surf = reg.mode === 'surf', k0 = surf ? 1 : 0;
  // 体积: f = max g (≤ 0 在里面); 面: f0 = 面本身, fb = 边界块的 max
  const fb = (x, y, z) => { let m = -Infinity; for (let k = k0; k < P.length; k++) { const g = gPiece(P[k], x, y, z); if (g > m) m = g; } return m; };
  const f0 = (x, y, z) => gPiece(P[0], x, y, z);
  const fv = surf ? fb : fb;
  // 线段 a → b 上 f 的零点 (fa、fb 异号): 割线 + 二分, 返回参数 t
  const root = (f, ax, ay, az, bx, by, bz, fa, fbv) => {
    let lo = 0, hi = 1, glo = fa, ghi = fbv;
    for (let it = 0; it < 30; it++) {
      let t = glo / (glo - ghi);
      if (!(t > lo && t < hi) || it % 3 === 2) t = 0.5 * (lo + hi);
      const g = f(ax + t * (bx - ax), ay + t * (by - ay), az + t * (bz - az));
      if (Math.abs(g) < 1e-9) return t;
      if ((g > 0) === (glo > 0)) { lo = t; glo = g; } else { hi = t; ghi = g; }
      if (hi - lo < 1e-7) break;
    }
    return glo / (glo - ghi) * (hi - lo) + lo;
  };
  const cache = new WeakMap();
  const memo = (obj, sub, make) => {
    let m = cache.get(obj);
    if (!m) cache.set(obj, m = new Map());
    if (m.has(sub)) return m.get(sub);
    const v = make(); m.set(sub, v); return v;
  };
  const nrm3 = (a, o) => { const l = Math.hypot(a[o], a[o + 1], a[o + 2]); if (l > 0) { a[o] /= l; a[o + 1] /= l; a[o + 2] /= l; } };

  /** 体积: 网格 { pos, dir, nrm, cols } (三角形汤) → 裁好的同样格式 */
  function clipMesh(m) {
    return memo(m.pos, m.cols || 0, () => {
      const pos = m.pos, nV = pos.length / 3, F = new Float64Array(nV);
      for (let i = 0; i < nV; i++) F[i] = fv(pos[3 * i], pos[3 * i + 1], pos[3 * i + 2]);
      const A = [['pos', 3, pos], ['dir', 3, m.dir], ['nrm', 3, m.nrm], ['cols', 3, m.cols]].filter(a => a[2]);
      const out = A.map(() => []);
      const vert = (i) => A.map(a => Array.from(a[2].subarray(a[1] * i, a[1] * i + a[1])));
      const lerpV = (i, j, t) => A.map((a, q) => { const n = a[1], r = []; for (let k = 0; k < n; k++) r.push(a[2][n * i + k] + t * (a[2][n * j + k] - a[2][n * i + k])); if (a[0] === 'dir' || a[0] === 'nrm') nrm3(r, 0); return r; });
      const emit = (vs) => { for (let k = 1; k + 1 < vs.length; k++) for (const v of [vs[0], vs[k], vs[k + 1]]) v.forEach((x, q) => out[q].push(...x)); };
      for (let t = 0; t < nV / 3; t++) {
        const i0 = 3 * t, fs = [F[i0], F[i0 + 1], F[i0 + 2]], inn = fs.map(f => f <= 0);
        if (inn[0] && inn[1] && inn[2]) { emit([vert(i0), vert(i0 + 1), vert(i0 + 2)]); continue; }
        if (!inn[0] && !inn[1] && !inn[2]) continue;
        const poly = [];
        for (let k = 0; k < 3; k++) {
          const i = i0 + k, j = i0 + (k + 1) % 3;
          if (inn[k]) poly.push(vert(i));
          if (inn[k] !== inn[(k + 1) % 3]) {
            const tt = root(fv, pos[3 * i], pos[3 * i + 1], pos[3 * i + 2], pos[3 * j], pos[3 * j + 1], pos[3 * j + 2], F[i], F[j]);
            poly.push(lerpV(i, j, tt));
          }
        }
        if (poly.length >= 3) emit(poly);
      }
      const r = { ...m };
      A.forEach((a, q) => { r[a[0]] = a[0] === 'cols' ? Uint8Array.from(out[q], x => Math.round(x)) : Float32Array.from(out[q]); });
      if (m.h) r.h = null;
      r.clipped = true;
      return r;
    });
  }

  /** 面: 网格与面的交线 → { segs: [{ p, d }] (每段两个点), segCols: [[r, g, b]] } */
  function sectionMesh(m, col) {
    return memo(m.pos, 'sec|' + (m.cols ? 1 : 0) + '|' + col, () => {
      const pos = m.pos, dir = m.dir, cols = m.cols, nV = pos.length / 3, F = new Float64Array(nV);
      for (let i = 0; i < nV; i++) F[i] = f0(pos[3 * i], pos[3 * i + 1], pos[3 * i + 2]);
      const segs = [], segCols = [];
      const at = (i, j) => {
        const tt = root(f0, pos[3 * i], pos[3 * i + 1], pos[3 * i + 2], pos[3 * j], pos[3 * j + 1], pos[3 * j + 2], F[i], F[j]);
        const p = [0, 1, 2].map(k => pos[3 * i + k] + tt * (pos[3 * j + k] - pos[3 * i + k]));
        const d = dir ? [0, 1, 2].map(k => dir[3 * i + k] + tt * (dir[3 * j + k] - dir[3 * i + k])) : null;
        if (d) nrm3(d, 0);
        const c = cols ? [0, 1, 2].map(k => cols[3 * i + k] + tt * (cols[3 * j + k] - cols[3 * i + k])) : null;
        return { p, d, c };
      };
      for (let t = 0; t < nV / 3; t++) {
        const i0 = 3 * t, s = [F[i0] > 0, F[i0 + 1] > 0, F[i0 + 2] > 0];
        if (s[0] === s[1] && s[1] === s[2]) continue;
        const pts = [];
        for (let k = 0; k < 3; k++) if (s[k] !== s[(k + 1) % 3]) pts.push(at(i0 + k, i0 + (k + 1) % 3));
        if (pts.length !== 2) continue;
        let [a, b] = pts;
        // 边界块: 段的两头都在外面 → 不要; 一头在外 → 切到边上
        if (k0 < P.length) {
          const ga = fb(...a.p), gb = fb(...b.p);
          if (ga > 0 && gb > 0) continue;
          if ((ga > 0) !== (gb > 0)) {
            const tt = root(fb, ...a.p, ...b.p, ga, gb), c = {
              p: a.p.map((x, k) => x + tt * (b.p[k] - x)), d: a.d ? a.d.map((x, k) => x + tt * (b.d[k] - x)) : null, c: a.c ? a.c.map((x, k) => x + tt * (b.c[k] - x)) : null };
            if (c.d) nrm3(c.d, 0);
            if (ga > 0) a = c; else b = c;
          }
        }
        segs.push({ p: Float32Array.from([...a.p, ...b.p]), d: a.d ? Float32Array.from([...a.d, ...b.d]) : undefined });
        segCols.push(a.c ? [0, 1, 2].map(k => Math.round((a.c[k] + b.c[k]) / 2)) : col);
      }
      return { segs, segCols };
    });
  }

  const segPD = s => (s instanceof Float32Array || Array.isArray(s)) ? { p: s, d: null } : { p: s.p, d: s.d || null };
  /** 体积: 一组线 (显示列表里的 line 项) → 只留区域里面的段 */
  function clipLine(ln) {
    const sub = [ln.segCols ? 1 : 0, ln.vAlpha ? 1 : 0].join('');
    const r = memo(ln.segs, 'L' + sub, () => {
      const segs = [], segCols = ln.segCols ? [] : null, vAlpha = ln.vAlpha ? [] : null;
      ln.segs.forEach((s0, si) => {
        const { p, d } = segPD(s0), n = p.length / 3, va = ln.vAlpha ? ln.vAlpha[si] : null;
        let cp = [], cd = [], ca = [];
        const flush = () => { if (cp.length >= 6) { segs.push(d ? { p: Float32Array.from(cp), d: Float32Array.from(cd) } : { p: Float32Array.from(cp) }); if (segCols) segCols.push(ln.segCols[si]); if (vAlpha) vAlpha.push(Float32Array.from(ca)); } cp = []; cd = []; ca = []; };
        const push = (i, j, t) => {
          for (let k = 0; k < 3; k++) cp.push(p[3 * i + k] + t * (p[3 * j + k] - p[3 * i + k]));
          if (d) { const q = [0, 1, 2].map(k => d[3 * i + k] + t * (d[3 * j + k] - d[3 * i + k])); nrm3(q, 0); cd.push(...q); }
          if (va) ca.push(va[i] + t * (va[j] - va[i]));
        };
        let fPrev = NaN;
        for (let i = 0; i < n; i++) {
          const f = fv(p[3 * i], p[3 * i + 1], p[3 * i + 2]);
          if (i > 0 && (f <= 0) !== (fPrev <= 0)) {
            const tt = root(fv, p[3 * i - 3], p[3 * i - 2], p[3 * i - 1], p[3 * i], p[3 * i + 1], p[3 * i + 2], fPrev, f);
            push(i - 1, i, tt);
            if (f > 0) flush();
          }
          if (f <= 0) push(i, i, 0);
          fPrev = f;
        }
        flush();
      });
      return { segs, segCols, vAlpha };
    });
    if (!r.segs.length) return null;
    const o = { ...ln, segs: r.segs };
    if (r.segCols) o.segCols = r.segCols;
    if (r.vAlpha) o.vAlpha = r.vAlpha;
    return o;
  }
  /** 面: 一组线穿过面的点 → Float32Array 位置 (3 个一组) 与视方向 */
  function crossLine(ln) {
    return memo(ln.segs, 'X', () => {
      const pts = [], dirs = [];
      for (const s0 of ln.segs) {
        const { p, d } = segPD(s0), n = p.length / 3;
        let fPrev = NaN;
        for (let i = 0; i < n; i++) {
          const f = f0(p[3 * i], p[3 * i + 1], p[3 * i + 2]);
          if (i > 0 && (f > 0) !== (fPrev > 0)) {
            const tt = root(f0, p[3 * i - 3], p[3 * i - 2], p[3 * i - 1], p[3 * i], p[3 * i + 1], p[3 * i + 2], fPrev, f);
            const q = [0, 1, 2].map(k => p[3 * i - 3 + k] + tt * (p[3 * i + k] - p[3 * i - 3 + k]));
            if (k0 < P.length && fb(...q) > 0) { fPrev = f; continue; }
            pts.push(...q);
            if (d) { const v = [0, 1, 2].map(k => d[3 * i - 3 + k] + tt * (d[3 * i + k] - d[3 * i - 3 + k])); nrm3(v, 0); dirs.push(...v); }
          }
          fPrev = f;
        }
      }
      return { pts: Float32Array.from(pts), dirs: dirs.length === pts.length && pts.length ? Float32Array.from(dirs) : null };
    });
  }
  /** 体积: 采样点 (位置 + 可选视方向 / 颜色) → 只留里面的 */
  function clipCloud(cl) {
    return memo(cl.pts, 'C|' + (cl.cols ? 1 : 0), () => {
      const n = cl.pts.length / 3, keep = [];
      for (let i = 0; i < n; i++) if (fv(cl.pts[3 * i], cl.pts[3 * i + 1], cl.pts[3 * i + 2]) <= 0) keep.push(i);
      const pick = (a, w) => { if (!a) return a; const o = new a.constructor(w * keep.length); keep.forEach((i, q) => { for (let k = 0; k < w; k++) o[w * q + k] = a[w * i + k]; }); return o; };
      return { ...cl, pts: pick(cl.pts, 3), dir: pick(cl.dir, 3), cols: pick(cl.cols, 3) };
    });
  }
  /** 一个点在不在里面 (体积) / 在不在面的边界块里面 (面) */
  const inside = (x, y, z) => fb(x, y, z) <= 0;
  return { reg, clipMesh, sectionMesh, clipLine, crossLine, clipCloud, inside, f0 };
}
