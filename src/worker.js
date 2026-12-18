// 计算 Worker: 收 { kind, args }, 回 { ok, data } (类型化数组走 transfer). 任务种类:
//   coneH / coneS   一自由度光锥 h 扫 / ψ 扫 的一段切片 (原窗体的采样点)
//   mesh1           一自由度晕面三角网格 ((h, α) 网格 + 边界二分裁剪)
//   bdry1           一自由度物理边界 (边界引擎 v4) + 平行光弧
//   obs1 / obs2     观测者视角发散焦散 (一 / 二自由度)
//   layers2         二自由度光锥的一段 h 层 (焦散或选定的平行光曲线 → 锥映射)
//   layers2h        二自由度光锥的指定 h 层 (只要显示曲线; 有曲线的 h 区间里加密用)
//   fill2           补线: 指定 h 层 + 按两侧层修剪成只画张开处 (逐点淡入), 见 app/spacing.js
//   mesh2           二自由度曲面网格: 相邻两层层线缝成三角形, 见 engine/stitch2.js
//   edges2          二自由度曲面边界线 (末端点身份 h-延拓) + 平行光弧
//   rims2           二自由度焦散面的外缘 (焦散∩有效区边, 沿 h 精确延拓); 选的不是焦散面时返回 null
//   cone1 / cone2   锥切片 (一自由度闭式 / 二自由度单层)
//   shell1 / shell2 发散度球壳 (DivShell 闭式)
//   sky             天空轮廓 (engine/skyline.js): 与灯无关的线只追一次 (按光路 + 取向族缓存在这个 Worker 里), 换灯只平移

import { setApex, baseNormalFromCompact, baseNormalTable, lpFaceFromCompact } from './engine/crystal.js';
import { LP, setIndex } from './engine/lp.js';
import { lightConeH, lightConeSwap, parallelArc, divergentOnCone } from './engine/cone.js';
import { lightConeBoundaries } from './engine/bdry4.js';
import { surfaceMesh1 } from './engine/mesh1.js';
import { lightCone2DofLayers, parallelArc2Dof, edges2Dof, resolveSurface, causticRims2Dof, rank1Fences } from './engine/epdiv.js';
import * as OC from './engine/obscaustic.js';
import { fold2DofFine, fold1DofFine, seam1DofFine } from './engine/obsfine.js';
import { computeShell, computeShell2Dof, poleLines2Dof } from './engine/divshell.js';
import { trimFill } from './app/spacing.js';
import { stitchLayers2 } from './engine/stitch2.js';
import { skyStepOf } from './engine/mesh2s.js';
import { meshShellSurface } from './engine/shellmesh.js';
import { chainOf, surfOfName, makeCreaseJudge, filterFolds, makeOutline } from './engine/skyline.js';
import { relPieces } from './engine/region.js';

function transferOf(obj, list = []) {
  if (obj && typeof obj === 'object') {
    if (ArrayBuffer.isView(obj)) { if (!list.includes(obj.buffer)) list.push(obj.buffer); return list; }
    for (const k in obj) transferOf(obj[k], list);
  }
  return list;
}

// 公共配置: 锥晶顶角 / 折射率 / 部分反射 (窗体二自由度恒用 ModePartial = true) / 文字语言
function setup(a) {
  setApex(a.apexUp, a.apexLo);
  LP.upperApexDeg = a.apexUp; LP.lowerApexDeg = a.apexLo;
  LP.partial = true;
  setIndex(a.n);
  OC.setLang(a.lang === 'en' ? 'en' : 'zh');
}

const f32of = pts => {          // [[x,y,z]…] → Float32Array
  const a = new Float32Array(pts.length * 3);
  for (let i = 0; i < pts.length; i++) { a[3 * i] = pts[i][0]; a[3 * i + 1] = pts[i][1]; a[3 * i + 2] = pts[i][2]; }
  return a;
};

// 焦散段 → { p: 位置, d: 精确视方向 }
const segPD = sg => ({ p: sg.pts3(), d: f32of(sg.d) });
function obsPack(fold, seams, asym, note) {
  const ridge = [], ridgeInf = [], seam = [];
  for (const sg of fold || []) {
    if (sg.p.length < 2) continue;
    (sg.truncated ? ridgeInf : ridge).push(segPD(sg));
  }
  for (const sg of seams || []) if (sg.p.length >= 2) seam.push(segPD(sg));
  return { ridge, ridgeInf, seam, asym: asym || [], note: note || '' };
}

// 折叠线只留真折痕 (闭式判据, engine/skyline.js): 网格按取样点上的弦夹角认折点 (它需要在尖上放顶点), 很窄的圈、很尖的 V、
//   两条边界线并在一起的边也会触发 —— 这些不是晕面的棱, 不该画成尖点脊线. 逐点算平行光里沿这张面的晕点速度 μ: 真折痕 μ = 0
//   (算出来 < 1e-9), 其余 1e-3 … 1. 判据面认不出 (降自由度的并集 / 单个面的光路) 就原样返回
function creaseOnly(special, a, dof, surfName, L, E) {
  if (!special || !special.some(f => f.kind === 'fold')) return special;
  try {
    const Kc = chainOf(a.fp, dof, !!a.lowitz, a.zeta, a.theta);
    const sf = dof === 1 ? { kind: 'dof1' } : surfOfName(surfName, Kc.nF);
    return sf ? filterFolds(special, makeCreaseJudge(Kc, sf), L, E) : special;
  } catch (e) { return special; }
}

const shift = (segs, eyeH) => { for (const sg of segs) for (const p of sg.p) p[2] += eyeH; };

// χ 在整个有效域上只剩舍入噪声 (Fibonacci 球面 4000 点, 有效点 |χ| 全 < 1e-12) ⟹ 退化
function chiDegenerate(c) {
  const f = OC.chiFieldOf(c, c.what), o = { ok: false };
  let n = 0, mx = 0;
  const N = 4000;
  for (let i = 0; i < N; i++) {
    const ph = Math.acos(1 - 2 * (i + 0.5) / N), th = Math.PI * (1 + Math.sqrt(5)) * (i + 0.5);
    const v = f([Math.sin(ph) * Math.cos(th), Math.sin(ph) * Math.sin(th), Math.cos(ph)], o);
    if (!o.ok || !Number.isFinite(v)) continue;
    n++; mx = Math.max(mx, Math.abs(v));
  }
  return n > 20 && mx < 1e-12;
}

// 天空轮廓的缓存: 光路 + 取向族 + 折射率 + 顶角 → 追好的线 (与灯无关)
const _skyCache = new Map();

const RUN = {
  // 天空轮廓: 晕在天球上占的区域的边界线. 返回 lines: [{ cls, i, j, k, on, p, d }] (cls: 一自由度 F 折叠线 / M 末端点轨迹;
  //   二自由度 A 降秩线 / B 边界面的折叠 / C 两个条件同时取等; T 截断边; R 区域切线), 三维位置 p 与视方向 d.
  //   a.surf: 二自由度画的是哪张晕面 (只出它的线); a.region: { mode, pieces } 冰晶的有效区域 (世界坐标, 米; region.js compileRegion)
  sky: a => {
    const dof = a.dof === 2 ? 2 : 1, t0 = Date.now();
    if (!a.fp || a.fp.length < 2) return { lines: [], ms: 0, note: 'single' };
    if (dof === 2 && rank1Fences(a.fp.map(lpFaceFromCompact), !!a.lowitz, a.zeta, a.theta)) return { lines: [], ms: 0, note: 'rank1' };
    const key = [a.fp.join('-'), dof, +!!a.lowitz, dof === 2 && a.lowitz ? 0 : a.zeta, dof === 2 && !a.lowitz ? 0 : a.theta, a.n, a.apexUp, a.apexLo].join('|');
    let O = _skyCache.get(key), fresh = false;
    if (!O) { O = makeOutline(chainOf(a.fp, dof, !!a.lowitz, a.zeta, a.theta), dof); if (_skyCache.size >= 6) _skyCache.clear(); _skyCache.set(key, O); fresh = true; }
    const er = a.el * Math.PI / 180, dx = a.dist * Math.cos(er), dz = a.dist * Math.sin(er) - a.eye, D = Math.hypot(dx, dz);
    let surf = 'all';
    if (dof === 2) { const sf = surfOfName(a.surf || 'caustic', a.fp.length); surf = !sf ? 'caustic' : sf.kind === 'J' ? 'caustic' : sf.off ? 'none' : sf.i; }      // 光路上没有这张面: 同引擎, 改用焦散
    const region = a.region && a.region.pieces ? { mode: a.region.mode, pieces: relPieces(a.region.pieces, a.eye, D) } : null;
    const ls = O.lamp(Math.atan2(dz, dx), { tauMax: a.maxD / D, surf, region, par: false });     // 截断 = 离灯的距离 (同晕面网格)
    const lines = ls.map(l => {
      const n = l.rho.length, p = new Float32Array(3 * n);
      for (let i = 0; i < n; i++) { const r = D * l.rho[i]; p[3 * i] = r * l.dir[3 * i]; p[3 * i + 1] = r * l.dir[3 * i + 1]; p[3 * i + 2] = a.eye + r * l.dir[3 * i + 2]; }
      return { cls: l.cls, i: l.i, j: l.j, k: l.k, on: l.on, p, d: l.dir };
    });
    return { lines, nF: a.fp.length, dof, ms: Date.now() - t0, fresh, note: O.degenerate ? 'rank1' : O.timedOut ? 'timeout' : O.refCut ? 'refcut' : '' };
  },

  coneH: a => lightConeH(a.fp, a.el, a.dist, a.eye, a.n, a.nH, a.nA, a.maxD, a.zeta, a.theta, a.from, a.to),
  coneS: a => lightConeSwap(a.fp, a.el, a.dist, a.eye, a.n, a.nA, a.nPsi, a.maxD, a.zeta, a.theta, a.from, a.to),
  mesh1: a => surfaceMesh1(a.fp, a.el, a.dist, a.eye, a.n, a.maxD, a.zeta, a.theta, { budget: a.budget }),
  // 一自由度晕面, 球壳法: 层 = 发散度球壳上的弧 (computeShell, 闭式), 相邻两层在视方向里对应着缝 (engine/mesh2s.js).
  //   临界半径取自三维边界线 (入射掠射 / 镜面掠射 / 出射临界, 光锥法的边界引擎, 几十毫秒) 离眼距离的极值与端点.
  //   超时 / 出错 → { ok: false }, 调用方留着 (h, α) 网格 (mesh1)
  //   分段并行 (a.rMin, a.rMax, a.rows: 这一段的半径范围与初始层数): 各段的点距一样 —— 按平行光弧 (r → 0 时的层线) 的天空长度
  //   与总预算 a.budgetAll 定 (各段算出来的相同), 密度不在段间跳
  mesh1s: a => {
    const er = a.el * Math.PI / 180, L = [a.dist * Math.cos(er), 0, a.dist * Math.sin(er)], E = [0, 0, a.eye];
    const nr = a.fp.map(baseNormalFromCompact), t0 = Date.now(), limit = a.maxMs || 30000;
    // 骨架里的三维边界线: 边界引擎 v4 (入射掠射 / 镜面掠射 / 出射临界, 几十毫秒)
    const b = lightConeBoundaries(a.fp, a.el, a.dist, a.eye, a.n, a.maxD, a.zeta, a.theta);
    const lines = [...b.entry, ...b.mirror, ...b.tir].map(c => ({ p: c.p || c, kind: 'edge' }));
    const sky = skyStepOf(parallelArc(a.fp, a.el, a.zeta, a.theta, a.n, E), E, a.budgetAll || a.budget || 60000);
    const compute = (r, o) => {
      const res = computeShell(nr, a.zeta, a.theta, a.n, L, E, r, true, 0, 360, { seeds: o.seeds, cancelled: () => Date.now() - t0 > limit });
      return { arcs: res.arcs.filter(q => q.p.length >= 1).map(q => ({ p: q.p, d: q.dir, closed: q.closed })), states: res.arcs.map(q => q.w) };
    };
    let m;
    try { m = meshShellSurface(compute, L, E, { maxD: a.maxD, lines, skyStep: sky, budget: a.budget, rMin: a.rMin, rMax: a.rMax, rows: a.rows, cancelled: () => Date.now() - t0 > limit }); }
    catch (e) { return { ok: false, why: String(e && e.message || e) }; }
    if (!(m.nTri > 0) && !m.special.length) return { ok: false, why: 'empty' };
    m.special = creaseOnly(m.special, a, 1, null, L, E);
    return { ok: true, pos: m.pos, dir: m.dir, h: m.h, nrm: m.nrm, nTri: m.nTri, lines: m.lines, special: m.special, rows: m.stat.rows, loose: m.stat.looseDeg, skipped: m.stat.skipped, open: m.stat.openDeg, filled: m.stat.holesFilled, ms: Date.now() - t0 };
  },

  bdry1: a => {
    const b = lightConeBoundaries(a.fp, a.el, a.dist, a.eye, a.n, a.maxD, a.zeta, a.theta);
    b.parArc = parallelArc(a.fp, a.el, a.zeta, a.theta, a.n, [0, 0, a.eye]);
    return b;
  },

  obs1: a => {
    const er = a.el * Math.PI / 180;
    const dvec = [a.dist * Math.cos(er), 0.0, a.dist * Math.sin(er) - a.eye];
    const c = OC.make1Dof(a.fp, baseNormalTable(), a.n, 'alpha', 0, a.zeta * Math.PI / 180, a.theta * Math.PI / 180,
      dvec, [0, 0, a.eye], a.maxD);
    // 退化光路 (如板晶 1-4-6-2: 天球映射与扫描轴对易, χ ≡ 0): 两个引擎都只追得出舍入噪声 → 不画, 给说明
    if (chiDegenerate(c)) return obsPack([], [], null, a.lang === 'en'
      ? 'χ ≡ 0 for this path and orientation (the sky map commutes with the sweep): degenerate, no fold caustic.'
      : '这条光路在此取向下 χ ≡ 0 (天球映射与扫描转轴对易): 退化, 没有折叠焦散.');
    const fold = fold1DofFine(c, 0.008);                  // 段端二分到精确终点 (两支在汇合处接上), 见 engine/obsfine.js
    let seams = null;
    if (a.seams) { seams = []; for (const w of OC.seamNames(c)) seams.push(...seam1DofFine(c, w, 0.008)); }
    const asym = a.asym ? OC.retroCircles(c, Math.max(50.0, a.maxD * 2.5)) : null;
    shift(fold, a.eye);
    if (seams) shift(seams, a.eye);
    const note = fold.length === 0 ? OC.diagnose(c, 60000, 0.008).verdict : '';
    return obsPack(fold, seams, asym, note);
  },

  obs2: a => {
    const er = a.el * Math.PI / 180;
    const dvec = [a.dist * Math.cos(er), 0.0, a.dist * Math.sin(er) - a.eye];
    // 降自由度 (epdiv.js orientRank1): 二自由度观测者焦散的方程 χ_内 = 0 处处成立, 追线只在噪声里打转 (几分钟).
    //   柱晶族 = 绕 c 轴各个角度下一自由度 (绕竖直轴) 族的并, 晕面是这些一自由度晕面 (同一个几何曲面, 有效范围不同) 的并,
    //   从眼看过去的轮廓也就是各自轮廓的并: 绕 c 轴每 30° 取一个, 各算一自由度观测者焦散合在一起. Lowitz 族只给说明
    if (rank1Fences(a.fp.map(lpFaceFromCompact), !!a.lowitz, a.zeta, a.theta)) {
      const en = a.lang === 'en';
      if (a.lowitz) return obsPack([], null, null, en ? 'This path drops to one degree of freedom with this orientation family; no 2-DOF observer caustic is computed.' : '这条光路在此取向族下降为一自由度, 不算二自由度观测者焦散.');
      const fold = [];
      for (let k = 0; k < 12; k++) {
        const c = OC.make1Dof(a.fp, baseNormalTable(), a.n, 'alpha', 0, a.zeta * Math.PI / 180, k * Math.PI / 6, dvec, [0, 0, a.eye], a.maxD);
        if (!chiDegenerate(c)) fold.push(...fold1DofFine(c, 0.008));
      }
      shift(fold, a.eye);
      return obsPack(fold, null, null, fold.length ? '' : (en ? 'Drops to one degree of freedom: no fold caustic for any spin.' : '降为一自由度: 各个绕 c 角下都没有折叠焦散.'));
    }
    const c2 = new OC.Ctx2({
      faces: a.fp, baseN: baseNormalTable(), n: a.n,
      mode: a.lowitz ? OC.Mode2.Lowitz : OC.Mode2.Column,
      fixedRad: (a.lowitz ? a.theta : a.zeta) * Math.PI / 180,
      dvec, eyePos: [0, 0, a.eye], maxDist: a.maxD,
    });
    const fold = fold2DofFine(c2, 0.0025, 4000);      // 修正版串线 (连续性匹配 + 更密), 见 engine/obsfine.js
    shift(fold, a.eye);
    const note = fold.length === 0
      ? (a.lang === 'en'
        ? '2-DOF: χ_inner=0 and χ_outer=0 have no common solution (or all solutions are invisible) — no 2-DOF fold caustic for this path/orientation.'
        : '二自由度: χ_内=0 与 χ_外=0 未同时可解 (或解全部不可见) — 该光路/取向下没有二自由度折叠焦散。')
      : '';
    return obsPack(fold, null, null, note);
  },

  layers2: a => {
    const lp = a.fp.map(lpFaceFromCompact);
    const surf = resolveSurface(lp, a.surf);
    return lightCone2DofLayers(lp, a.el, a.dist, a.eye, a.nH, a.nG, a.maxD, a.lowitz, a.zeta, a.theta, surf, a.from, a.to, null, true);
  },

  layers2h: a => {
    const lp = a.fp.map(lpFaceFromCompact);
    const surf = resolveSurface(lp, a.surf);
    return a.hs.map(h => ({ h, curves: lightCone2DofLayers(lp, a.el, a.dist, a.eye, 1, a.nG, a.maxD, a.lowitz, a.zeta, a.theta, surf, 0, 1, h, true)[0].curves }));
  },

  fill2: a => {
    const lp = a.fp.map(lpFaceFromCompact);
    const surf = resolveSurface(lp, a.surf);
    return a.items.map(it => {
      const curves = lightCone2DofLayers(lp, a.el, a.dist, a.eye, 1, a.nG, a.maxD, a.lowitz, a.zeta, a.theta, surf, 0, 1, it.h, true)[0].curves;
      return { h: it.h, curves, kept: trimFill({ curves, pa: { curves: it.pa }, pb: { curves: it.pb } }, a.d) };
    });
  },

  mesh2: a => stitchLayers2(a.layers, a.L, a.D, a.feats || null, { eye: a.eye, maxD: a.maxD }),

  rims2: a => {
    const lp = a.fp.map(lpFaceFromCompact);
    if (resolveSurface(lp, a.surf) !== 'caustic') return null;
    return causticRims2Dof(lp, a.el, a.dist, a.eye, a.maxD, a.lowitz, a.zeta, a.theta, a.nG);
  },

  edges2: a => {
    const lp = a.fp.map(lpFaceFromCompact);
    const surf = resolveSurface(lp, a.surf);
    const e = edges2Dof(lp, a.el, a.dist, a.eye, a.maxD, a.lowitz, a.zeta, a.theta, surf, null, true);
    // 极点线 (engine/divshell.js poleLines2Dof): 只在一个灯光仰角上存在的边界线 (Lowitz: 过灯的水平面里), 上面按 h 延拓的
    //   追不出来; 闭式直接给, 按角点上的另一条边界归到同一个桶里 (画法、网格骨架都与其它边界线一样)
    if (surf && surf !== 'caustic') {
      const el = a.el * Math.PI / 180, L = [a.dist * Math.cos(el), 0, a.dist * Math.sin(el)], E = [0, 0, a.eye];
      for (const pl of poleLines2Dof(a.fp.map(baseNormalFromCompact), a.lowitz ? 'lowitz' : 'column', a.lowitz ? a.theta : a.zeta, a.n, L, E, true, a.maxD, surf.replace('deg', 'seam'))) {
        e[pl.other === 'entry' ? 'entry' : pl.other.startsWith('seam') ? 'seam' : 'tir'].push({ p: pl.p, d: pl.d });
        e.tracks.push({ kind: 'pole', label: surf + '|' + pl.other, n: pl.p.length / 3, h0: NaN, h1: NaN, nShadow: 0 });
      }
    }
    e.parArc = parallelArc2Dof(lp, a.el, a.eye, a.nG, a.lowitz, a.zeta, a.theta, surf, true);
    e.surf = surf;
    return e;
  },

  cone1: a => divergentOnCone(a.fp, a.h, a.el, a.dist, a.eye, a.zeta, a.theta, a.n),

  cone2: a => {
    // 二自由度的"锥切片" = 光锥计算里仰角 h 的那一层 (焦散或选定曲线经锥映射)
    const lp = a.fp.map(lpFaceFromCompact);
    const surf = resolveSurface(lp, a.surf);
    const h = Math.max(-89.99, Math.min(89.99, a.h));
    return lightCone2DofLayers(lp, a.el, a.dist, a.eye, 1, a.nG, a.maxD, a.lowitz, a.zeta, a.theta, surf, 0, 1, h, true)[0];
  },

  // 二自由度的晕面与层线, 球壳法: 层 = 发散度球壳上的轮廓 (computeShell2Dof, 每层直接算).
  //   返回网格 (pos / dir / h / nrm)、各层的线 lines: [{ r, curves: [{ p, d }] }]、特殊线 special (折叠线 / 焦线); 超时或出错 → { ok: false }
  //   网格构建见 engine/shellmesh.js: 骨架 = 特殊点 / 特殊线 (末端点、折点、焦点 + a.lines = 已经解出的三维边界线 [{ p, kind }]),
  //   对应段按参数直接铺. 分段并行: a.rMin / a.rMax / a.rows = 这一段的半径范围与初始层数; 各段共用的点距按平行光弧与
  //   总预算 a.budgetAll 在这里算 (各段算出来的一样)
  mesh2s: a => {
    const nr = a.fp.map(baseNormalFromCompact);
    let sf = a.surfFence;
    if (sf && sf.length > 4 && /^\d+$/.test(sf.substring(4)) && parseInt(sf.substring(4), 10) > nr.length - 2) sf = null;
    let wantC = sf === null;
    const fam = a.lowitz ? 'lowitz' : 'column', fixed = a.lowitz ? a.theta : a.zeta;
    const t0 = Date.now(), limit = a.maxMs || 60000;
    const lp = a.fp.map(lpFaceFromCompact), surf = resolveSurface(lp, a.surf || 'caustic');
    // 降自由度 (见 epdiv.js orientRank1): 焦散 = 整个晕面 = 各条边界曲线的像之并 (重合的弧在 shellmesh 里去重、首尾相接的接起来)
    const allF = wantC && !!rank1Fences(lp, !!a.lowitz, a.zeta, a.theta);
    if (allF) wantC = false;
    const sky = skyStepOf(parallelArc2Dof(lp, a.el, a.eye, 101, !!a.lowitz, a.zeta, a.theta, surf, true), a.E, a.budgetAll || a.budget || 60000);
    // 每层直接算 (引擎全搜 + 相邻层的状态点当种子)
    const compute = (r, o) => {
      const res = computeShell2Dof(nr, fam, fixed, a.n, a.L, a.E, r, true, wantC, nm => allF || nm === sf, { seeds: o.seeds, keepStates: true, skyStep: 2 });
      return { arcs: res.curves.filter(c => (wantC ? c.kind === 0 : allF ? c.kind !== 0 : c.name === sf) && c.p.length >= 1).map(c => ({ p: c.p, d: c.dir, closed: c.closed })), focal: wantC ? res.focalP : [], states: res.states || null };
    };
    let m;
    try { m = meshShellSurface(compute, a.L, a.E, { maxD: a.maxD, lines: a.lines || [], skyStep: sky, budget: a.budget, rMin: a.rMin, rMax: a.rMax, rows: a.rows, union: allF, cancelled: () => Date.now() - t0 > limit }); }
    catch (e) { return { ok: false, why: String(e && e.message || e) }; }
    if (!(m.nTri > 0) && !m.special.length) return { ok: false, why: 'empty' };
    if (!allF) m.special = creaseOnly(m.special, a, 2, sf === null ? 'caustic' : sf, a.L, a.E);
    return { ok: true, pos: m.pos, dir: m.dir, h: m.h, nrm: m.nrm, nTri: m.nTri, lines: m.lines, special: m.special, rows: m.stat.rows, loose: m.stat.looseDeg, skipped: m.stat.skipped, open: m.stat.openDeg, filled: m.stat.holesFilled, ms: Date.now() - t0 };
  },

  shell1: a => {
    const nr = a.fp.map(baseNormalFromCompact);
    return shellPack1(computeShell(nr, a.zeta, a.theta, a.n, a.L, a.E, a.r, true, 0, 360));
  },

  shell2: a => {
    const nr = a.fp.map(baseNormalFromCompact);
    // 这条光路上没有选中的那条边界 (如无反弹光路选了 "反弹1·接缝") → 与晕面一致, 回退到焦散
    let sf = a.surfFence;
    const nBounce = nr.length - 2;
    if (sf && sf.length > 4 && /^\d+$/.test(sf.substring(4)) && parseInt(sf.substring(4), 10) > nBounce) sf = null;
    const wantC = a.selCaustic || (sf === null && !a.selBdr);
    const wantF = nm => nm === sf || (nm === 'entry' ? a.bdrEntry : nm.startsWith('seam') ? a.bdrSeam : a.bdrTir);
    const r = computeShell2Dof(nr, a.lowitz ? 'lowitz' : 'column', a.lowitz ? a.theta : a.zeta, a.n, a.L, a.E, a.r, true, wantC, wantF);
    return shellPack2(r, wantC);
  },
};

function shellPack1(res) {
  const curves = [];
  for (let k = 0; k < res.polylines.length; k++) curves.push({ p: f32of(res.polylines[k]), d: f32of(res.polylineDirs[k]) });
  const ends = [], endDirs = [], folds = [], foldDirs = [];
  for (const e of res.ends) if (e.p && e.dir && e.inAlphaRange) { ends.push(e.p); endDirs.push(e.dir); }
  for (const a of res.arcs) for (let k = 0; k < a.foldP.length; k++) { folds.push(a.foldP[k]); foldDirs.push(a.foldDir[k]); }
  const cusps = res.cuspP.slice();
  return {
    curves, kinds: curves.map(() => 0),
    ends: f32of(ends), endDirs: f32of(endDirs), folds: f32of(folds), foldDirs: f32of(foldDirs),
    cusps: f32of(cusps), ok: res.ok, note: res.ok ? '' : res.note,
    nArcs: curves.length, nEnds: ends.length, nFolds: folds.length,
  };
}

function shellPack2(res, wantC) {
  const curves = [], kinds = [];
  let nCau = 0, nFen = 0;
  for (const cu of res.curves) {
    curves.push({ p: f32of(cu.p), d: f32of(cu.dir) });
    kinds.push(cu.kind === 0 ? 5 : cu.kind);      // 5 = 二自由度焦散; 1..4 = 边界像 (掠入 / 出射临界 / 接缝 / 蓝边)
    if (cu.kind === 0) nCau++; else nFen++;
  }
  return {
    curves, kinds,
    // 末端点: 焦散的末端 (落在篱笆像上) + 篱笆像自己的角点末端 (入射掠射与出射临界等两条篱笆相交处)
    ends: f32of(res.endP.concat(res.fenceEndP || [])), endDirs: f32of(res.endDir.concat(res.fenceEndDir || [])), folds: new Float32Array(0), foldDirs: new Float32Array(0),
    cusps: f32of(res.cuspP), ok: !res.note, note: res.note || '', wantC,
    nArcs: curves.length, nCau, nFen, nEnds: res.endP.length + (res.fenceEndP || []).length,
  };
}

onmessage = e => {
  const { kind, args } = e.data;
  try {
    setup(args);
    const data = RUN[kind](args);
    postMessage({ ok: true, data }, transferOf(data));
  } catch (err) {
    postMessage({ ok: false, error: String((err && err.stack) || err) });
  }
};
