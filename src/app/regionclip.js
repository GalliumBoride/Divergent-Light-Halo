// 按冰晶的有效区域 (engine/region.js) 裁剪显示列表. 三维与天空视图共用一份显示列表, 所以两边一起变.
//   体积: 晕面网格逐个三角形裁到区域里面 (切口处在棱上二分到区域的面上), 线逐段裁, 采样点 / 标记只留里面的;
//   面:   晕面网格与这张面的交线 = 截面 (这就是看到的晕), 边界线穿过这张面的地方画成点.
// 结果按 (数据对象, 区域) 缓存: 拖灯时网格换了才重算, 只改显示开关不重算.
// 区域可能比三角形 / 线段还细 (半顶角几度的圆锥远处只有几米粗, 远处的三角形也有几米): 三个顶点都在外面不等于整个三角形在外面.
//   各块面的 g 都是 1-Lipschitz 的 (到球面 / 平面 / 轴的距离; 圆锥 |⊥|cos α − t sin α 的梯度也是单位长), 所以
//   三角形里任一点 f ≥ max_顶点 f − 最长边: 这个下界 > 0 才敢整块丢掉, 否则一分为四再看 (至多 DEPTH 层, 边长到 tol 为止).
//   线段同理: 两头都在外面时 f ≥ (f_a + f_b − 长度)/2. 区域是凸的 (各块都是凸集的交), 三个顶点都在里面 = 整块在里面.
import { gPiece } from '../engine/region.js';

const DEPTH = 5;

export function makeClipper(reg, tol = 0) {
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
      // 顶点 = 各属性的数组 (A 的顺序, 第 0 个是位置); 中点: 线性插值, 方向与法向再归一
      const mid = (a, b) => A.map((at, q) => { const r = a[q].map((x, k) => 0.5 * (x + b[q][k])); if (at[0] === 'dir' || at[0] === 'nrm') nrm3(r, 0); return r; });
      const lerp = (a, b, t) => A.map((at, q) => { const r = a[q].map((x, k) => x + t * (b[q][k] - x)); if (at[0] === 'dir' || at[0] === 'nrm') nrm3(r, 0); return r; });
      const edge = (a, b) => Math.hypot(a[0][0] - b[0][0], a[0][1] - b[0][1], a[0][2] - b[0][2]);
      const clipTri = (vs, fs) => {
        const inn = fs.map(f => f <= 0), poly = [];
        for (let k = 0; k < 3; k++) {
          const a = vs[k], b = vs[(k + 1) % 3];
          if (inn[k]) poly.push(a);
          if (inn[k] !== inn[(k + 1) % 3]) poly.push(lerp(a, b, root(fv, ...a[0], ...b[0], fs[k], fs[(k + 1) % 3])));
        }
        if (poly.length >= 3) emit(poly);
      };
      const tri = (vs, fs, depth) => {
        if (fs[0] <= 0 && fs[1] <= 0 && fs[2] <= 0) { emit(vs); return; }
        const e = Math.max(edge(vs[0], vs[1]), edge(vs[1], vs[2]), edge(vs[2], vs[0]));
        if (Math.max(fs[0], fs[1], fs[2]) - e > 0) return;                       // 整块在外面 (Lipschitz 下界)
        // 有顶点在里面: 切口按棱上的根连直线, 三角形比切口的弯曲大得多时才细分 (边长 > 25 tol); 全在外面却排除不了: 细分到 tol
        const mixed = fs[0] <= 0 || fs[1] <= 0 || fs[2] <= 0;
        if (depth >= DEPTH || e <= (mixed ? 25 * tol : tol)) { if (mixed) clipTri(vs, fs); return; }
        const m01 = mid(vs[0], vs[1]), m12 = mid(vs[1], vs[2]), m20 = mid(vs[2], vs[0]);
        const fm = [m01, m12, m20].map(v => fv(...v[0]));
        tri([vs[0], m01, m20], [fs[0], fm[0], fm[2]], depth + 1);
        tri([m01, vs[1], m12], [fm[0], fs[1], fm[1]], depth + 1);
        tri([m20, m12, vs[2]], [fm[2], fm[1], fs[2]], depth + 1);
        tri([m01, m12, m20], fm, depth + 1);
      };
      for (let t = 0; t < nV / 3; t++) {
        const i0 = 3 * t, fs = [F[i0], F[i0 + 1], F[i0 + 2]];
        if (fs[0] <= 0 && fs[1] <= 0 && fs[2] <= 0) { emit([vert(i0), vert(i0 + 1), vert(i0 + 2)]); continue; }
        // 快速丢: 离区域比三角形大得多的
        const e = Math.max(Math.hypot(pos[3 * i0] - pos[3 * i0 + 3], pos[3 * i0 + 1] - pos[3 * i0 + 4], pos[3 * i0 + 2] - pos[3 * i0 + 5]),
          Math.hypot(pos[3 * i0 + 3] - pos[3 * i0 + 6], pos[3 * i0 + 4] - pos[3 * i0 + 7], pos[3 * i0 + 5] - pos[3 * i0 + 8]),
          Math.hypot(pos[3 * i0 + 6] - pos[3 * i0], pos[3 * i0 + 7] - pos[3 * i0 + 1], pos[3 * i0 + 8] - pos[3 * i0 + 2]));
        if (Math.max(fs[0], fs[1], fs[2]) - e > 0) continue;
        tri([vert(i0), vert(i0 + 1), vert(i0 + 2)], fs, 0);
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
      // 三个顶点在面的同一侧, 面却可能从三角形中间穿过 (面比三角形小或弯得厉害): |f0| 的 Lipschitz 下界排除不了就细分
      const V = i => ({ p: [pos[3 * i], pos[3 * i + 1], pos[3 * i + 2]], d: dir ? [dir[3 * i], dir[3 * i + 1], dir[3 * i + 2]] : null, c: cols ? [cols[3 * i], cols[3 * i + 1], cols[3 * i + 2]] : null });
      const mixV = (a, b, t) => { const o = { p: a.p.map((x, k) => x + t * (b.p[k] - x)), d: a.d ? a.d.map((x, k) => x + t * (b.d[k] - x)) : null, c: a.c ? a.c.map((x, k) => x + t * (b.c[k] - x)) : null }; if (o.d) nrm3(o.d, 0); return o; };
      const cut = (vs, fs) => {
        const s = fs.map(f => f > 0), pts = [];
        for (let k = 0; k < 3; k++) if (s[k] !== s[(k + 1) % 3]) { const a = vs[k], b = vs[(k + 1) % 3]; pts.push(mixV(a, b, root(f0, ...a.p, ...b.p, fs[k], fs[(k + 1) % 3]))); }
        return pts.length === 2 ? pts : null;
      };
      const pend = [];
      const sub = (vs, fs, depth) => {
        const s = fs.map(f => f > 0);
        if (s[0] !== s[1] || s[1] !== s[2]) { const pr = cut(vs, fs); if (pr) pend.push(pr); return; }
        const e = Math.max(...[[0, 1], [1, 2], [2, 0]].map(([i, j]) => Math.hypot(vs[i].p[0] - vs[j].p[0], vs[i].p[1] - vs[j].p[1], vs[i].p[2] - vs[j].p[2])));
        if (Math.max(...fs.map(Math.abs)) - e > 0 || depth >= DEPTH || e <= tol) return;
        const m = [mixV(vs[0], vs[1], 0.5), mixV(vs[1], vs[2], 0.5), mixV(vs[2], vs[0], 0.5)], fm = m.map(v => f0(...v.p));
        sub([vs[0], m[0], m[2]], [fs[0], fm[0], fm[2]], depth + 1); sub([m[0], vs[1], m[1]], [fm[0], fs[1], fm[1]], depth + 1);
        sub([m[2], m[1], vs[2]], [fm[2], fm[1], fs[2]], depth + 1); sub(m, fm, depth + 1);
      };
      for (let t = 0; t < nV / 3; t++) {
        const i0 = 3 * t, s = [F[i0] > 0, F[i0 + 1] > 0, F[i0 + 2] > 0];
        if (s[0] === s[1] && s[1] === s[2]) {
          const e = Math.max(Math.hypot(pos[3 * i0] - pos[3 * i0 + 3], pos[3 * i0 + 1] - pos[3 * i0 + 4], pos[3 * i0 + 2] - pos[3 * i0 + 5]),
            Math.hypot(pos[3 * i0 + 3] - pos[3 * i0 + 6], pos[3 * i0 + 4] - pos[3 * i0 + 7], pos[3 * i0 + 5] - pos[3 * i0 + 8]),
            Math.hypot(pos[3 * i0 + 6] - pos[3 * i0], pos[3 * i0 + 7] - pos[3 * i0 + 1], pos[3 * i0 + 8] - pos[3 * i0 + 2]));
          if (Math.max(Math.abs(F[i0]), Math.abs(F[i0 + 1]), Math.abs(F[i0 + 2])) - e > 0) continue;
          sub([V(i0), V(i0 + 1), V(i0 + 2)], [F[i0], F[i0 + 1], F[i0 + 2]], 0);
        } else { const pts = []; for (let k = 0; k < 3; k++) if (s[k] !== s[(k + 1) % 3]) pts.push(at(i0 + k, i0 + (k + 1) % 3)); if (pts.length === 2) pend.push(pts); }
      }
      for (const pr of pend) {
        let [a, b] = pr;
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

  // 折线加密: 相邻两点 (同在外面 / 同侧) 中间可能藏着区域时 (1-Lipschitz 下界排除不了) 插中点, 返回新的 { p, d, va }
  const refine = (p, d, va, f, sameSideOk) => {
    const n = p.length / 3;
    if (n < 2) return { p, d, va };
    const op = [], od = d ? [] : null, oa = va ? [] : null;
    const put = (x, dd, a) => { op.push(...x); if (od) od.push(...dd); if (oa) oa.push(a); };
    const rec = (A, B, fa, fb2, depth) => {
      const l = Math.hypot(B.x[0] - A.x[0], B.x[1] - A.x[1], B.x[2] - A.x[2]);
      if (!sameSideOk(fa, fb2, l) && depth < 2 * DEPTH && l > tol) {
        const M = { x: A.x.map((v, k) => 0.5 * (v + B.x[k])), d: A.d ? A.d.map((v, k) => 0.5 * (v + B.d[k])) : null, a: A.a !== undefined ? 0.5 * (A.a + B.a) : undefined };
        if (M.d) nrm3(M.d, 0);
        const fm = f(...M.x);
        rec(A, M, fa, fm, depth + 1); put(M.x, M.d, M.a); rec(M, B, fm, fb2, depth + 1);
      }
    };
    const pt = i => ({ x: [p[3 * i], p[3 * i + 1], p[3 * i + 2]], d: d ? [d[3 * i], d[3 * i + 1], d[3 * i + 2]] : null, a: va ? va[i] : undefined });
    let A = pt(0), fa = f(...A.x);
    put(A.x, A.d, A.a);
    for (let i = 1; i < n; i++) { const B = pt(i), fb2 = f(...B.x); rec(A, B, fa, fb2, 0); put(B.x, B.d, B.a); A = B; fa = fb2; }
    if (op.length === p.length) return { p, d, va };
    return { p: Float32Array.from(op), d: od ? Float32Array.from(od) : null, va: oa ? Float32Array.from(oa) : null };
  };
  // 体积: 两头都在外面时中间可能进区域 (同在里面则整段在里面, 区域是凸的); 面: 两头同侧时中间可能穿过面两次
  const volOk = (fa, fb2, l) => !(fa > 0 && fb2 > 0) || fa + fb2 - l > 0;
  const surfOk = (fa, fb2, l) => (fa > 0) !== (fb2 > 0) || Math.abs(fa) + Math.abs(fb2) - l > 0;
  const segPD = s => (s instanceof Float32Array || Array.isArray(s)) ? { p: s, d: null } : { p: s.p, d: s.d || null };
  /** 体积: 一组线 (显示列表里的 line 项) → 只留区域里面的段 */
  function clipLine(ln) {
    const sub = [ln.segCols ? 1 : 0, ln.vAlpha ? 1 : 0].join('');
    const r = memo(ln.segs, 'L' + sub, () => {
      const segs = [], segCols = ln.segCols ? [] : null, vAlpha = ln.vAlpha ? [] : null;
      ln.segs.forEach((s0, si) => {
        const r0 = segPD(s0), rf = refine(r0.p, r0.d, ln.vAlpha ? ln.vAlpha[si] : null, fv, volOk), p = rf.p, d = rf.d, n = p.length / 3, va = rf.va;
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
        const r0 = segPD(s0), { p, d } = refine(r0.p, r0.d, null, f0, surfOk), n = p.length / 3;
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
