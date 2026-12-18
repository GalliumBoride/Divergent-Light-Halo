// 冰晶的有效区域: 只有落在这块区域里的冰晶才算. 两类:
//   体积 (vol): 球 / 长方体 / 圆柱 / 圆锥 / 平板层 —— 晕面只留区域里面的部分, 区域的边把晕面切出新的边 (晕面外缘);
//   面 (surf):  平面 / 球面 / 圆柱面 / 圆锥面 —— 冰晶只在这张面上, 晕面与它的交线 (截面) 就是看到的晕.
// 世界坐标 (米): 眼在 (0, 0, 眼高), 灯在 (D cos Σ, 0, D sin Σ), z 朝上, x 指向灯的方位.
//
// 每种形状编译成几块光滑的面 (piece), 每块一个函数 g (区域里面 g ≤ 0, 量纲是长度, 大致是到这块面的有符号距离):
//   sph  球:   g = |X − c| − r
//   pl   平面: g = n·X − d
//   cyl  圆柱侧面: g = |(X − c) 垂直于轴的分量| − r
//   cone 圆锥侧面 (顶点 c, 轴 a, 半顶角 α): g = |垂直分量|·cos α − (X − c)·a·sin α   (只含轴所指的那一半, 背面那一半 g > 0)
// 体积 = 各块 g ≤ 0 同时成立; 面 = 第 0 块 g = 0, 其余各块 g ≤ 0 是它的边界 (圆柱面 / 圆锥面的两头).

const DEG = Math.PI / 180;

export const REGION_SHAPES = {
  vol: ['sphere', 'box', 'cylinder', 'cone', 'slab'],
  surf: ['plane', 'sphere', 'cylinder', 'cone'],
};

/** 轴方向: tilt = 离竖直向上的角 (度), azim = 方位 (度, 从灯的方位起逆时针) */
export function axisOf(tilt, azim) {
  const t = tilt * DEG, p = azim * DEG;
  return [Math.sin(t) * Math.cos(p), Math.sin(t) * Math.sin(p), Math.cos(t)];
}

/** 这种形状用到哪些参数 (界面只显示这些) */
export function regionFields(kind, shape) {
  const f = ['cx', 'cy', 'cz'];
  if (shape === 'sphere') f.push('r');
  else if (shape === 'box') f.push('sx', 'sy', 'sz', 'yaw');
  else if (shape === 'cylinder') f.push('r', 'len', 'tilt', 'azim');
  else if (shape === 'cone') f.push('ang', 'len', 'tilt', 'azim');
  else if (shape === 'slab') f.push('th', 'tilt', 'azim');
  else if (shape === 'plane') f.push('tilt', 'azim');
  return f;
}

/**
 * 换形状时的默认参数 (按当前的灯与眼; 晕面多半挤在灯–眼连线附近、离眼不远, 默认的区域都切到它):
 *   球 = 灯与眼正中间、半径 0.35 D; 长方体 = 正中间 D/2 × D/4 × D/4; 圆柱 = 正中间竖着、半径 D/3;
 *   圆锥 = 灯朝眼照的一束光 (顶点在灯、轴指向眼、半顶角 8°、长 D); 平板层 = 贴地、厚度为灯高的一半;
 *   平面 = 灯与眼之间半高处的水平面; 球面 = 以眼为心、半径 D/4 (发散度球壳 ρ = 1/4); 圆柱面 = 以眼为轴、半径 D/4; 圆锥面 = 同圆锥.
 * L, E: 灯 / 眼 (米); 返回参数表 (合并进状态)
 */
export function regionDefaults(kind, shape, L, E) {
  const D = Math.hypot(L[0] - E[0], L[1] - E[1], L[2] - E[2]) || 1;
  const mid = [(L[0] + E[0]) / 2, (L[1] + E[1]) / 2, (L[2] + E[2]) / 2];
  const r1 = x => Math.round(x * 100) / 100;
  const o = { kind, shape, cx: r1(mid[0]), cy: r1(mid[1]), cz: r1(mid[2]), r: r1(0.35 * D), sx: r1(D / 2), sy: r1(D / 4), sz: r1(D / 4), yaw: 0,
    len: r1(D), ang: 8, th: r1(Math.max(0.5, L[2] / 2)), tilt: 0, azim: 0 };
  // 灯 → 眼的方向
  const u = [(E[0] - L[0]) / D, (E[1] - L[1]) / D, (E[2] - L[2]) / D];
  const toEye = { cx: r1(L[0]), cy: r1(L[1]), cz: r1(L[2]), tilt: r1(Math.acos(Math.max(-1, Math.min(1, u[2]))) / DEG), azim: r1(Math.atan2(u[1], u[0]) / DEG), len: r1(D), ang: 8 };
  if (shape === 'cone') Object.assign(o, toEye);
  if (shape === 'slab') { o.cz = r1(o.th / 2); }
  if (shape === 'cylinder') { o.r = r1(kind === 'surf' ? D / 4 : D / 3); o.len = r1(Math.max(2 * Math.abs(L[2] - E[2]), D)); if (kind === 'surf') { o.cx = r1(E[0]); o.cy = r1(E[1]); o.cz = r1(E[2]); } }
  if (shape === 'sphere' && kind === 'surf') { o.cx = r1(E[0]); o.cy = r1(E[1]); o.cz = r1(E[2]); o.r = r1(D / 4); }
  if (shape === 'plane') { o.tilt = 0; o.azim = 0; }
  return o;
}

/** 状态 → { mode, pieces, key }; 不开或参数不对 → null */
export function compileRegion(R) {
  if (!R || !R.on) return null;
  const num = x => (Number.isFinite(+x) ? +x : 0);
  const c = [num(R.cx), num(R.cy), num(R.cz)], kind = R.kind === 'surf' ? 'surf' : 'vol', sh = R.shape;
  const P = [];
  const plane = (n, p) => P.push({ t: 'pl', n, d: n[0] * p[0] + n[1] * p[1] + n[2] * p[2] });
  if (sh === 'sphere') { if (!(num(R.r) > 0)) return null; P.push({ t: 'sph', c, r: num(R.r) }); }
  else if (sh === 'box' && kind === 'vol') {
    const y = num(R.yaw) * DEG, ex = [Math.cos(y), Math.sin(y), 0], ey = [-Math.sin(y), Math.cos(y), 0], ez = [0, 0, 1];
    const hs = [num(R.sx) / 2, num(R.sy) / 2, num(R.sz) / 2];
    if (!(hs[0] > 0 && hs[1] > 0 && hs[2] > 0)) return null;
    [ex, ey, ez].forEach((e, k) => {
      for (const s of [1, -1]) plane([s * e[0], s * e[1], s * e[2]], [c[0] + s * hs[k] * e[0], c[1] + s * hs[k] * e[1], c[2] + s * hs[k] * e[2]]);
    });
  } else if (sh === 'cylinder') {
    const a = axisOf(num(R.tilt), num(R.azim)), h = num(R.len) / 2;
    if (!(num(R.r) > 0) || !(h > 0)) return null;
    P.push({ t: 'cyl', c, a, r: num(R.r) });
    plane(a, [c[0] + h * a[0], c[1] + h * a[1], c[2] + h * a[2]]);
    plane([-a[0], -a[1], -a[2]], [c[0] - h * a[0], c[1] - h * a[1], c[2] - h * a[2]]);
  } else if (sh === 'cone') {
    const a = axisOf(num(R.tilt), num(R.azim)), al = num(R.ang) * DEG, H = num(R.len);
    if (!(al > 0 && al < Math.PI / 2) || !(H > 0)) return null;
    P.push({ t: 'cone', c, a, ca: Math.cos(al), sa: Math.sin(al) });
    plane(a, [c[0] + H * a[0], c[1] + H * a[1], c[2] + H * a[2]]);
  } else if (sh === 'slab' && kind === 'vol') {
    const n = axisOf(num(R.tilt), num(R.azim)), h = num(R.th) / 2;
    if (!(h > 0)) return null;
    plane(n, [c[0] + h * n[0], c[1] + h * n[1], c[2] + h * n[2]]);
    plane([-n[0], -n[1], -n[2]], [c[0] - h * n[0], c[1] - h * n[1], c[2] - h * n[2]]);
  } else if (sh === 'plane' && kind === 'surf') {
    plane(axisOf(num(R.tilt), num(R.azim)), c);
  } else return null;
  return { mode: kind, pieces: P, key: JSON.stringify([kind, P]) };
}

/** 一块面的 g (米或灯距, 看 piece 用哪个单位) */
export function gPiece(p, x, y, z) {
  switch (p.t) {
    case 'sph': return Math.hypot(x - p.c[0], y - p.c[1], z - p.c[2]) - p.r;
    case 'pl': return p.n[0] * x + p.n[1] * y + p.n[2] * z - p.d;
    case 'cyl': {
      const dx = x - p.c[0], dy = y - p.c[1], dz = z - p.c[2], t = dx * p.a[0] + dy * p.a[1] + dz * p.a[2];
      return Math.hypot(dx - t * p.a[0], dy - t * p.a[1], dz - t * p.a[2]) - p.r;
    }
    case 'cone': {
      const dx = x - p.c[0], dy = y - p.c[1], dz = z - p.c[2], t = dx * p.a[0] + dy * p.a[1] + dz * p.a[2];
      return Math.hypot(dx - t * p.a[0], dy - t * p.a[1], dz - t * p.a[2]) * p.ca - t * p.sa;
    }
  }
  return 0;
}

/** 平移缩放: 世界 (米) → 以眼为原点、灯距 D 为单位 (天空轮廓引擎用) */
export function relPieces(pieces, eyeZ, D) {
  const tr = c => [c[0] / D, c[1] / D, (c[2] - eyeZ) / D];
  return pieces.map(p => {
    if (p.t === 'pl') return { t: 'pl', n: p.n, d: (p.d - p.n[2] * eyeZ) / D };
    if (p.t === 'sph') return { t: 'sph', c: tr(p.c), r: p.r / D };
    if (p.t === 'cyl') return { t: 'cyl', c: tr(p.c), a: p.a, r: p.r / D };
    return { ...p, c: tr(p.c) };
  });
}

/** 点在区域里的余量: 体积 = −max g (> 0 在里面); 面 = 只看边界块 (第 1 块起). skip = 不看的那一块 */
export function insideMargin(reg, x, y, z, skip = -1) {
  let m = Infinity;
  const k0 = reg.mode === 'surf' ? 1 : 0;
  for (let k = k0; k < reg.pieces.length; k++) {
    if (k === skip) continue;
    const g = -gPiece(reg.pieces[k], x, y, z);
    if (g < m) m = g;
  }
  return m;
}

/**
 * 画区域本身用的三角形 (三维里半透明) 与轮廓线. 平面 / 平板层没有边, 画成以 (中心在平面上的投影) 为心、半径 ext 的圆盘.
 *   返回 { tris: Float32Array (三角形顶点), lines: [Float32Array (折线)] }
 */
export function regionGeometry(R, ext) {
  const reg = compileRegion(R);
  if (!reg) return null;
  const num = x => (Number.isFinite(+x) ? +x : 0);
  const c = [num(R.cx), num(R.cy), num(R.cz)];
  const tris = [], lines = [], grid = [];
  const basis = a => {      // a 的两个垂直方向
    const t = Math.abs(a[2]) < 0.9 ? [0, 0, 1] : [1, 0, 0];
    let u = [a[1] * t[2] - a[2] * t[1], a[2] * t[0] - a[0] * t[2], a[0] * t[1] - a[1] * t[0]];
    const n = Math.hypot(...u); u = u.map(x => x / n);
    const v = [a[1] * u[2] - a[2] * u[1], a[2] * u[0] - a[0] * u[2], a[0] * u[1] - a[1] * u[0]];
    return [u, v];
  };
  const quad = (p00, p10, p01, p11) => tris.push(...p00, ...p10, ...p11, ...p00, ...p11, ...p01);
  // 旋转面: 轴上 t, 半径 rad(t); 母线取 nt 段, 一圈 72 段
  const lathe = (o, a, ts, rad, caps, fill) => {
    const [u, v] = basis(a), N = 72;
    const at = (t, k) => { const ph = 2 * Math.PI * k / N, r = rad(t); return [o[0] + t * a[0] + r * (Math.cos(ph) * u[0] + Math.sin(ph) * v[0]), o[1] + t * a[1] + r * (Math.cos(ph) * u[1] + Math.sin(ph) * v[1]), o[2] + t * a[2] + r * (Math.cos(ph) * u[2] + Math.sin(ph) * v[2])]; };
    for (let i = 0; i + 1 < ts.length; i++) for (let k = 0; k < N; k++) quad(at(ts[i], k), at(ts[i], k + 1), at(ts[i + 1], k), at(ts[i + 1], k + 1));
    for (const t of caps) {
      const ring = [];
      for (let k = 0; k <= N; k++) ring.push(...at(t, k));
      lines.push(Float32Array.from(ring));
      if (fill && rad(t) > 0) { const ctr = [o[0] + t * a[0], o[1] + t * a[1], o[2] + t * a[2]]; for (let k = 0; k < N; k++) tris.push(...ctr, ...at(t, k), ...at(t, k + 1)); }
    }
    for (const k of [0, N / 4, N / 2, 3 * N / 4]) { const l = []; for (const t of ts) l.push(...at(t, k)); lines.push(Float32Array.from(l)); }
  };
  const disk = (o, n, rad) => {
    const [u, v] = basis(n), N = 96, ring = [];
    const at = k => { const ph = 2 * Math.PI * k / N; return [o[0] + rad * (Math.cos(ph) * u[0] + Math.sin(ph) * v[0]), o[1] + rad * (Math.cos(ph) * u[1] + Math.sin(ph) * v[1]), o[2] + rad * (Math.cos(ph) * u[2] + Math.sin(ph) * v[2])]; };
    for (let k = 0; k < N; k++) tris.push(...o, ...at(k), ...at(k + 1));
    for (let k = 0; k <= N; k++) ring.push(...at(k));
    lines.push(Float32Array.from(ring));
    // 网格线 (看得出平面的方位, 只画在三维里: 天空里它们挤在地平线附近): 几条平行线
    for (let j = -3; j <= 3; j++) {
      const s = j / 4 * rad, w = Math.sqrt(Math.max(0, rad * rad - s * s));
      for (const [e, f] of [[u, v], [v, u]]) grid.push(Float32Array.from([...[0, 1, 2].map(i => o[i] + s * e[i] - w * f[i]), ...[0, 1, 2].map(i => o[i] + s * e[i] + w * f[i])]));
    }
  };
  const sh = R.shape;
  if (sh === 'sphere') {
    const r = num(R.r), NA = 36, NB = 72;
    const at = (i, k) => { const th = Math.PI * i / NA, ph = 2 * Math.PI * k / NB; return [c[0] + r * Math.sin(th) * Math.cos(ph), c[1] + r * Math.sin(th) * Math.sin(ph), c[2] + r * Math.cos(th)]; };
    for (let i = 0; i < NA; i++) for (let k = 0; k < NB; k++) quad(at(i, k), at(i, k + 1), at(i + 1, k), at(i + 1, k + 1));
    { const l = []; for (let k = 0; k <= NB; k++) l.push(...at(NA / 2, k)); lines.push(Float32Array.from(l)); }
    for (const k of [0, NB / 4]) { const l = []; for (let i = 0; i <= NA; i++) l.push(...at(i, k)); for (let i = NA; i >= 0; i--) l.push(...at(i, k + NB / 2)); lines.push(Float32Array.from(l)); }
  } else if (sh === 'box') {
    const y = num(R.yaw) * DEG, ex = [Math.cos(y), Math.sin(y), 0], ey = [-Math.sin(y), Math.cos(y), 0], ez = [0, 0, 1];
    const hs = [num(R.sx) / 2, num(R.sy) / 2, num(R.sz) / 2];
    const V = (i, j, k) => [0, 1, 2].map(q => c[q] + i * hs[0] * ex[q] + j * hs[1] * ey[q] + k * hs[2] * ez[q]);
    for (const s of [-1, 1]) {
      quad(V(s, -1, -1), V(s, 1, -1), V(s, -1, 1), V(s, 1, 1));
      quad(V(-1, s, -1), V(1, s, -1), V(-1, s, 1), V(1, s, 1));
      quad(V(-1, -1, s), V(1, -1, s), V(-1, 1, s), V(1, 1, s));
    }
    for (const s of [-1, 1]) for (const t of [-1, 1]) {
      lines.push(Float32Array.from([...V(-1, s, t), ...V(1, s, t)]), Float32Array.from([...V(s, -1, t), ...V(s, 1, t)]), Float32Array.from([...V(s, t, -1), ...V(s, t, 1)]));
    }
  } else if (sh === 'cylinder') {
    const a = axisOf(num(R.tilt), num(R.azim)), h = num(R.len) / 2, r = num(R.r);
    const ts = []; for (let i = 0; i <= 12; i++) ts.push(-h + 2 * h * i / 12);
    lathe(c, a, ts, () => r, [-h, h], R.kind !== 'surf');      // 面: 两头不封口
  } else if (sh === 'cone') {
    const a = axisOf(num(R.tilt), num(R.azim)), H = num(R.len), ta = Math.tan(num(R.ang) * DEG);
    const ts = []; for (let i = 0; i <= 16; i++) ts.push(H * i / 16);
    lathe(c, a, ts, t => t * ta, [H], R.kind !== 'surf');
  } else if (sh === 'slab' || sh === 'plane') {
    const n = axisOf(num(R.tilt), num(R.azim));
    const hs = sh === 'slab' ? [num(R.th) / 2, -num(R.th) / 2] : [0];
    for (const s of hs) disk([c[0] + s * n[0], c[1] + s * n[1], c[2] + s * n[2]], n, ext);
  }
  return { tris: Float32Array.from(tris), lines, grid, mode: reg.mode };
}
