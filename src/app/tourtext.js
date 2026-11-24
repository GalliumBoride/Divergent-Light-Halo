// 新手引导 (教程) 的文字: 键 → [中文, English]. 每一步 tour.<id>.t = 标题, .b = 正文 (HTML), .try = 「动手试试」(没有就不显示).
// 写法: 先说这块界面管什么事, 再说怎么用; 一步只让访客做一件小事. 步骤表与判定在 tour.js.
export default {
  'bar.tour': ['教程', 'Tutorial'],
  'bar.tourTitle': ['一步步带你把这个工具用一遍', 'A guided, hands-on tour of the tool'],
  'tour.next': ['下一步', 'Next'], 'tour.back': ['上一步', 'Back'], 'tour.skip': ['跳过教程', 'Skip tour'],
  'tour.start': ['开始', 'Start the tour'], 'tour.finish': ['完成', 'Finish'], 'tour.close': ['关闭教程', 'Close the tour'],
  'tour.count': ['{i} / {n}', '{i} / {n}'],
  'tour.try': ['动手试试', 'Try it'], 'tour.done': ['做到了', 'Done'],
  'tour.keep': ['留在现在的场景', 'Keep this scene'], 'tour.restore': ['换回我原来的设置', 'Restore my settings'], 'tour.reset': ['回到默认场景', 'Back to the default scene'],

  'tour.welcome.t': ['欢迎 — 路灯下的冰晕, 立体地看', 'Welcome — lamp halos, in 3D'],
  'tour.welcome.b': [
    '<p>太阳很远, 阳光是平行的, 所以日晕只是天上的一条弧. 路灯很近: 每一粒冰晶看到的灯都在不同的方向, 晕就不再是一条弧, 而是悬在你和灯之间的<b>一张曲面</b>.</p>'
    + '<p>这个工具把这张曲面精确地算出来, 并告诉你站在那里会看到什么.</p>'
    + '<p>教程约 3 分钟, 带你把整个工具用一遍. 几乎每一步都有一件小事让你动手 — 页面一直是活的, 放心去点.</p>',
    '<p>The Sun is far away and its light is parallel, so a sun halo is just an arc on the sky. A street lamp is close: every ice crystal sees it in a different direction, and the halo is no longer an arc but <b>a surface hanging in the air</b> between you and the lamp.</p>'
    + '<p>This tool computes that surface exactly, and shows what you would see standing there.</p>'
    + '<p>The tour takes about 3 minutes and walks you through the whole tool. Almost every step has one small thing to try — the page stays live, so go ahead and touch it.</p>'],
  'tour.welcome.note': ['教程从一个简单的例子 (路灯幻日) 开始. 你现在的设置会先存起来, 结束时可以换回去.', 'The tour starts from a simple example (lamp sundogs). Your current settings are saved first and can be restored at the end.'],

  'tour.view3d.t': ['三维场景: 从旁边看这张晕面', 'The 3D scene: the halo from the outside'],
  'tour.view3d.b': [
    '<p>橙点是<b>灯</b>, 蓝点是你的<b>眼睛</b>, 网格是地面. 彩色的曲面就是<b>晕面</b>: 冰晶只有落在这张面上, 才能把灯光沿选定的光路送进你的眼睛. 面上的彩线是它的<b>边界</b>.</p>'
    + '<p>颜色是从你的位置看的: 绿 = 离你近, 蓝 = 离你远, 越暗 = 比眼睛高 (或低) 得越多. 色条在视图上方.</p>',
    '<p>The orange dot is the <b>lamp</b>, the blue dot is your <b>eye</b>, the grid is the ground. The coloured sheet is the <b>halo surface</b>: only crystals on this sheet send lamp light into your eye along the chosen ray path. The coloured lines on it are its <b>boundaries</b>.</p>'
    + '<p>Colours are from your point of view: green = near you, blue = far away, darker = farther above (or below) eye level. The scale is above the views.</p>'],
  'tour.view3d.try': ['在三维视图里拖动旋转, 滚轮缩放 (右键拖动平移). 右上角的「斜看 / 侧面 / 俯视 / 从眼睛」是几个固定机位.', 'Drag inside the 3D view to orbit and scroll to zoom (right-drag pans). <b>Oblique / Side / Top / Eye</b> in its corner are fixed viewpoints.'],

  'tour.sky.t': ['观测者天空: 你实际看到的样子', 'The observer’s sky: what you actually see'],
  'tour.sky.b': [
    '<p>同一张晕面, 换成从眼睛看出去: 这就是你在天上 (或照片里) 看到的晕. 带光芒的橙点是灯, 绿线是地平线, × 是正背对灯的方向.</p>'
    + '<p>这个例子 (板晶幻日) 里它是穿过灯的一条细带: 平躺的板晶把光送出去时坡度不变, 所以面上每一粒冰晶看起来都差不多和灯一样高 — 就像日晕里的幻日总和太阳等高.</p>'
    + '<p>鼠标悬停可以读方位、仰角和离灯的角距.</p>',
    '<p>The same surface, now seen from the eye: this is the halo in your sky (or in your photo). The rayed orange dot is the lamp, the green line is the horizon, and × marks the direction straight away from the lamp.</p>'
    + '<p>In this example (lamp sundogs) it is a thin streak through the lamp: a flat plate crystal sends light on at the same slope it arrived with, so every crystal on the surface appears at about the lamp’s height — just as sundogs sit level with the Sun.</p>'
    + '<p>Hover to read azimuth, elevation and the angle from the lamp.</p>'],
  'tour.sky.try': ['在天空视图里拖动转头, 滚轮改视场. 「朝灯 / 天顶 / 背灯」一键转向, 下拉框换镜头 (鱼眼、直线、全景).', 'Drag inside the sky view to look around and scroll to change the field of view. <b>Lamp / Zenith / Away</b> re-aim it; the menu changes the lens (fisheye, rectilinear, panorama).'],

  'tour.lamp.t': ['① 灯与眼', '① Lamp and eye'],
  'tour.lamp.b': [
    '<p>先摆好场景. <b>灯仰角 Σ</b> 是从眼睛看, 灯比地平线高多少度; <b>眼高</b>是眼睛离地面多高 (0 = 贴着地面). 上面的小图画的就是这个几何关系.</p>'
    + '<p>改任何一项, 两个视图都立刻重算.</p>',
    '<p>First set the scene. <b>Elevation Σ</b> is how high the lamp stands above the horizon as seen from your eye; <b>Eye height</b> lifts the eye off the ground (0 = eye on the ground). The little diagram shows this geometry.</p>'
    + '<p>Change anything and both views are recomputed at once.</p>'],
  'tour.lamp.try': ['把<b>灯仰角 Σ</b> 拖到 25° 左右, 看晕面和天空怎么跟着变.', 'Drag <b>Elevation Σ</b> up to about 25° and watch the surface and the sky follow.'],

  'tour.path.t': ['② 光路', '② Ray path'],
  'tour.path.b': [
    '<p><b>光路</b>决定出现的是哪一种晕: 它按顺序列出光在冰晶里碰到的面. <b>3-5</b> = 从柱面 3 进、从柱面 5 出 (22° 晕、幻日、切弧都是它).</p>'
    + '<p>面号: 1 / 2 = 上、下底面, 3–8 = 六个柱面 (侧面), 13–18 / 23–28 = 锥面. 首尾之间的面是内部反射. 多条光路用 <b>;</b> 隔开, 可以一起画.</p>',
    '<p>The <b>ray path</b> decides which halo you get: it lists, in order, the crystal faces the light meets. <b>3-5</b> = in through side face 3, out through side face 5 (the path behind the 22° halo, sundogs and tangent arcs).</p>'
    + '<p>Faces: 1 / 2 = the top and bottom (basal) faces, 3–8 = the six side (prism) faces, 13–18 / 23–28 = pyramid faces. Faces between the first and the last are internal reflections. Separate several paths with <b>;</b> to draw them together.</p>'],
  'tour.path.try': ['把输入框里的光路改成 <b>1-3</b> (从顶面进、从侧面出: 环天顶弧).', 'Change the path in the box to <b>1-3</b> (in through the top face, out through a side face: the circumzenithal arc).'],

  'tour.crystal.t': ['也可以直接在晶体上点', 'Or simply click the crystal'],
  'tour.crystal.b': [
    '<p>记不住面号也没关系: 这里画着一粒冰晶, 按顺序点它的面就能拼出光路. 绿 = 入射面, 蓝 = 内部反射, 红 = 出射面 — 现在的光路已经标在上面了.</p>'
    + '<p>「退一格」去掉最后一个面, 「+ 一条」再加一条光路, 「清空」重来; 「锥晶」换成带锥面的晶体.</p>',
    '<p>No need to memorise face numbers: this is a crystal you can click. Click its faces in order to build the path. Green = entry face, blue = internal reflection, red = exit face — the current path is already marked on it.</p>'
    + '<p><b>Undo</b> removes the last face, <b>+ Path</b> starts another path, <b>Clear</b> empties the box; <b>Pyramid</b> switches to a crystal with pyramid faces.</p>'],
  'tour.crystal.try': ['按住晶体拖一拖, 把它转过来看看各个面.', 'Press and drag the crystal to turn it and look at its faces.'],

  'tour.orient.t': ['③ 晶体取向', '③ Crystal orientation'],
  'tour.orient.b': [
    '<p>同一条光路, 冰晶在空中的姿态不同, 晕也不同.</p>'
    + '<p><b>板晶 / Parry / 自定义</b>: 晶体只能绕竖直轴转 — <i>一个自由度</i>, 晕是一张曲面.</p>'
    + '<p><b>柱晶 / Lowitz</b>: 还多一个角可以转 — <i>两个自由度</i>, 能把光送进眼睛的晶体填满一整块空间. 画出来的是它最亮的那层外皮 (<b>焦散</b>), 也可以在「二自由度曲面」里换成别的边界.</p>',
    '<p>The same ray path gives different halos depending on how the crystals hang in the air.</p>'
    + '<p><b>Plate / Parry / Custom</b>: the crystal can only spin about the vertical — <i>one degree of freedom</i>; the halo is a single sheet.</p>'
    + '<p><b>Column / Lowitz</b>: one more angle is free — <i>two degrees of freedom</i>; the crystals that light your eye now fill a whole volume. What is drawn is its brightest skin, the <b>caustic</b> (or another boundary, chosen under “2-DOF surface”).</p>'],
  'tour.orient.try': ['点<b>柱晶</b>: 光路 1-3 变成下侧弧, 这次画成一层层的线.', 'Click <b>Column</b>: path 1-3 becomes the infralateral arc, now drawn as stacked layer lines.'],

  'tour.presets.t': ['常见晕弧: 现成的例子', 'Common arcs: ready-made examples'],
  'tour.presets.b': [
    '<p>不想自己一项项配? 这个菜单里有十几种经典的晕. 选一个, 它会一次设好光路、晶体取向、灯仰角和天空的视角.</p>',
    '<p>Rather not set everything by hand? This menu holds a dozen classic halos. Pick one and it sets the ray path, the crystal orientation, the lamp elevation and the sky view in one go.</p>'],
  'tour.presets.try': ['点开<b>常见晕弧</b>, 选<b>上/下切弧</b>.', 'Open <b>Common arcs</b> and choose <b>Tangent arcs</b>.'],

  'tour.layers.t': ['显示: 一层层地开关', 'Layers: switch things on and off'],
  'tour.layers.b': [
    '<p>画出来的每样东西都是一个图层: <b>晕面</b>本身; 它的<b>边界</b> (光路到那里刚好走不通 — 光只是擦着入射面, 或在出射面碰上全反射); <b>焦散</b> (观测者天上最亮的线); 还有几条参考线 — 橙色虚线是<b>平行光弧</b>, 即把灯换成同样高度的太阳时这条光路给出的经典晕弧.</p>'
    + '<p>右边的数字是找到了几段; 每个 <b>?</b> 用大白话解释这个词. 视图上方的「显示设置」按钮收起 / 展开这一栏 (手机上是「显示」页签).</p>',
    '<p>Everything drawn is a layer: the <b>halo surface</b> itself; its <b>boundaries</b> (where the ray path just stops working — the light only grazes the entry face, or meets total reflection at the exit face); the <b>caustic</b> (the brightest lines in the observer’s sky); and a few reference marks — the dashed orange <b>parallel-light arc</b> is the classic arc this ray path would give if the lamp were a far-away sun at the same height.</p>'
    + '<p>The number on the right is how many pieces were found; every <b>?</b> explains the term in plain words. The <b>Display</b> button above the views hides or shows this panel (on a phone it is the Display tab).</p>'],
  'tour.layers.try': ['勾上<b>发散焦散 (观测者)</b>, 看天空视图里多出来的粗线.', 'Tick <b>Divergent caustic (observer)</b> and look for the thick new lines in the sky view.'],

  'tour.colour.t': ['颜色与不透明度', 'Colour and opacity'],
  'tour.colour.b': [
    '<p><b>着色</b>默认从观测者的角度上色: 近 = 绿, 远 = 蓝, 比眼睛高 (或低) 得越多越暗. 也可以只看远近、只看高度, 或按灯处仰角 h、发散度 ρ、单色、每条光路一种颜色.</p>'
    + '<p><b>不透明度</b>调低后晕面变透, 被它挡住的线和后面的几层就露出来了. 两个自由度时, <b>画法</b>可以在层线、曲面、两者都画之间切换.</p>',
    '<p><b>Colour by</b> paints the surface from the observer’s point of view by default: near = green, far = blue, darker = farther above (or below) eye level. You can also colour by distance only, height only, the cone elevation h, the divergency ρ, a single colour, or one colour per ray path.</p>'
    + '<p>Lower the <b>opacity</b> and the surface turns see-through, revealing the lines and sheets behind it. With two degrees of freedom, <b>Draw as</b> switches between layer lines, a solid surface, or both.</p>'],
  'tour.colour.try': ['把<b>不透明度</b>拖到 50% 左右. 想看实心的面, 再把<b>画法</b>改成「曲面」.', 'Drag <b>opacity</b> down to about 50%. For a solid sheet, also set <b>Draw as</b> to “Surface”.'],

  'tour.tools.t': ['工具: 切一刀, 或垫一张照片', 'Tools: slice the halo, or put a photo under it'],
  'tour.tools.b': [
    '<p><b>锥切片</b>: 只看灯以某一个角度 h 照到的那一层晶体 — 晕面就是这样一层层算出来的.</p>'
    + '<p><b>发散度球壳</b>: 以眼睛为球心切一刀. ρ = 球的半径 ÷ 灯距: ρ 很小 = 冰晶就在你眼前, 和日晕一样; ρ ≈ 1 = 冰晶和灯差不多远, 路灯晕最与众不同的地方.</p>'
    + '<p><b>底图对比</b>: 把你拍的照片垫在天空视图下面, 和算出来的对一对.</p>',
    '<p><b>Cone slice</b>: only the crystals the lamp lights at one angle h — the surface is computed layer by layer like this.</p>'
    + '<p><b>Divergency shell</b>: cut the halo with a sphere around your eye. ρ = sphere radius ÷ lamp distance: a small ρ means crystals right in front of you, the same as a sun halo; ρ ≈ 1 means crystals about as far away as the lamp, where lamp halos differ most.</p>'
    + '<p><b>Photo overlay</b>: put your own photo under the sky view and match it against the computed halo.</p>'],
  'tour.tools.try': ['打开<b>发散度球壳</b>, 再拖 κ 滑块, 看那条切线在晕面上扫过.', 'Switch on <b>Divergency shell</b>, then drag the κ slider to sweep the cut across the surface.'],

  'tour.results.t': ['结果: 算出了什么', 'Results: what was computed'],
  'tour.results.b': [
    '<p>每条光路一张卡片: 算了多少、用了多久、网格自检过没过.</p>'
    + '<p>视图是空的? 先看这里 — 没有晕的原因会写出来 (这个取向下光路走不通、晶体都在灯后方 …).</p>'
    + '<p>所有结果都是精确解出来的, 不是随机撒光线.</p>',
    '<p>One card per ray path: how much was computed, how long it took, and whether the mesh passed its self-check.</p>'
    + '<p>Views empty? Look here first — the reason is spelled out (the path cannot work for this orientation, every crystal is behind the lamp, …).</p>'
    + '<p>Everything is solved exactly, not sampled with random rays.</p>'],

  'tour.more.t': ['更多选项', 'More options'],
  'tour.more.b': [
    '<p>平时用不着调的都收在这里:</p>'
    + '<p><b>灯距 D</b> — 眼到灯的距离 (默认 20 m). 眼睛在地面上时它只是整个场景的比例尺, 天上的样子不变.<br><b>精度</b> — 网格更密, 也更慢.<br><b>截断距离</b> — 只画离灯这么远以内的部分 (有的晕面一直伸到无穷远).<br><b>折射率 n</b>、<b>锥顶角</b> — 换一种材料、换锥晶的形状.</p>',
    '<p>Things you rarely need to touch live here:</p>'
    + '<p><b>Distance D</b> — eye to lamp (20 m by default). With the eye on the ground it only sets the scale of the scene; the sky looks the same.<br><b>Quality</b> — a finer mesh, and slower.<br><b>Truncation</b> — draw only the part within this distance of the lamp (some surfaces run off to infinity).<br><b>Refractive index n</b>, <b>apex angles</b> — another material, another pyramid shape.</p>'],

  'tour.bar.t': ['顶栏: 语言、术语、导出', 'Top bar: language, glossary, export'],
  'tour.bar.b': [
    '<p>圆角条显示计算进度和用时. <b>中 / EN</b> 切换语言; <b>教程</b>随时重开这份引导; 书本图标是<b>术语表</b>, 所有名词的解释都在里面; <b>导出</b>把当前视图存成图片 (PNG), 或把晕面、边界的坐标存成数据 (CSV).</p>',
    '<p>The pill shows progress and computing time. <b>中 / EN</b> switches the language; <b>Tutorial</b> reopens this tour at any time; the book icon opens the <b>Glossary</b>, where every term is explained; <b>Export</b> saves the current views as an image (PNG), or the surface and boundary coordinates as data (CSV).</p>'],

  'tour.done.t': ['可以自己玩了', 'You’re all set'],
  'tour.done.b': [
    '<p>接下来可以试试:</p><ul><li>「常见晕弧」里的 Parry 弧、Lowitz 弧、Wegener 反日弧;</li><li>用 <b>;</b> 同时画两条光路 (如 <b>3-5; 3-1-5</b>), 着色选「按光路」;</li><li>在「工具 → 底图对比」里载入一张路灯晕的照片来对.</li></ul><p>想再看一遍, 点顶栏的<b>教程</b>.</p>',
    '<p>Things to try next:</p><ul><li>Parry arcs, Lowitz arcs and the Wegener anthelic arc under <b>Common arcs</b>;</li><li>two paths at once with <b>;</b> (for example <b>3-5; 3-1-5</b>), coloured <b>by ray path</b>;</li><li>a photo of a real lamp halo under <b>Tools → Photo overlay</b>.</li></ul><p>To see this tour again, click <b>Tutorial</b> in the top bar.</p>'],
  'tour.done.ask': ['教程里改动了场景: 留着它, 还是换回你原来的设置?', 'The tour changed the scene: keep it, or go back to your own settings?'],
};
