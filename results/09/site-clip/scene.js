/* calibration-twin: how far each of the four unknowns is from the twin's known truth, in units of its tolerance, as
   measurements k = 0, 1, ..., 10 and then 27 are added; random order (red, left) against the order chosen by the
   gradients (blue, right). Bars: median over 100 repeats of |estimate - truth| / tolerance; whiskers to the 95th
   percentile; the vertical line at 1 is the tolerance. These are ERRORS against a known truth, not uncertainty widths
   (the run files store no uncertainty). Number above each panel: % of the 100 repeats whose criteria hold at k.
   Marks on the k strip: the rule's median count, k = 3 (gradients, blue) and k = 6 (random, red).
   Silent clip: the beats are seconds set here. No words in the frame: numbers, symbols (alpha, E, T_b, s, k), ticks.
   Data: dataset "steps" inlined by data.mjs from data-steps.csv, written by derive.py from
   results/09/runs/strat-seq.json and strat-rand.json.
   Rendered at 1920x1080 and scaled to 1280x720 in the final encode; nothing in the bottom 25 % (y > 810 px here). */

// Beats (seconds): k = 0 from the start, then one step per second for k = 1..10, a longer gap before k = 27, hold.
const KS = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 27];
const STEP_T = [0, 1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5, 8.5, 9.5, 10.5, 12.0];
const TR = 0.6, T_END = 15.0;            // bar transition; the final state is complete at 12.6 s and held to 15.0 s
window.MX_TIMINGS = { total: T_END, lines: KS.map((k, i) => ({ i: i + 1, text: 'k=' + k, start: STEP_T[i],
  end: i + 1 < KS.length ? STEP_T[i + 1] : T_END, section: 1 })) };
const F = MX.setup({ style: 'hanji-light', format: '16:9', lang: 'en' });
const S = MX.S, px = MX.px;

const PAL = S.name === 'hanji-dark'
  ? { blue: '#5C8CFF', orange: '#FEA413', green: '#3DDC84', red: '#FF5C5C', ink: '#DCD8D4', grid: '#3E3A38' }
  : { blue: '#23438E', orange: '#C25609', green: '#017939', red: '#C4181F', ink: '#1C1C1E', grid: '#D6D2C6' };
if (S.bg !== (S.name === 'hanji-dark' ? '#1E1C1A' : '#F3EDDF')) throw new Error('unexpected background ' + S.bg);

// ---------- data ----------
const DS = MX.data('steps');
const COLS = ['a', 'E', 'T', 's'];
function series(strat) {
  const out = {};
  DS.data.strat.forEach((st, i) => {
    if (st !== strat) return;
    out[DS.data.k[i]] = { med: COLS.map(c => DS.data[c + '_med'][i]), p95: COLS.map(c => DS.data[c + '_p95'][i]),
                          hold: DS.data.hold_pct[i], countMedian: DS.data.count_median[i] };
  });
  for (const k of KS) if (!out[k]) throw new Error(`missing ${strat} k=${k}`);
  return out;
}
const PANELS = [
  { strat: 'rand', color: PAL.red, x: px(115) },
  { strat: 'seq', color: PAL.blue, x: px(1005) }
].map(P => Object.assign(P, { d: series(P.strat) }));
for (const P of PANELS) {
  P.mark = P.d[0].countMedian;                       // 6 (random), 3 (gradients): the rule's median count
  if (KS.indexOf(P.mark) < 0) throw new Error('median count not on the k strip: ' + P.mark);
}

// ---------- layout (px at 1920x1080) ----------
const XMAX = 3.5;                                    // error / tolerance axis 0 .. 3.5 (largest 95th pct: 3.21)
const SYM_W = px(90), SCALE_W = px(640);
const ROW_Y = [px(420), px(505), px(590), px(675)], BAR_H = px(40);
const AXIS_Y = px(720);
const STRIP_Y = px(150);                             // top of the k labels
const SLOT_X = KS.map((k, i) => px(i <= 10 ? 420 + 95 * i : 420 + 95 * 10 + 165));
const GAP_X = (SLOT_X[10] + SLOT_X[11]) / 2;

// Step index and transition progress at time t.
function stepAt(t) {
  let i = 0;
  for (let j = 0; j < STEP_T.length; j++) if (t >= STEP_T[j]) i = j;
  const u = i === 0 ? 1 : MX.win(t, STEP_T[i], STEP_T[i] + TR);
  return { i, u };
}
const lerpArr = (a, b, u) => a.map((v, j) => v + (b[j] - v) * u);

function tri(ctx, x, y, w, h, color, alpha) {        // filled triangle pointing down, tip at (x, y + h)
  ctx.save(); ctx.globalAlpha *= alpha; ctx.fillStyle = color;
  ctx.beginPath(); ctx.moveTo(x - w / 2, y); ctx.lineTo(x + w / 2, y); ctx.lineTo(x, y + h); ctx.closePath(); ctx.fill();
  ctx.restore();
}

MX.run(function scene(ctx, t) {
  const a = MX.win(t, 0, 0.6, 'outCubic');
  const { i, u } = stepAt(t);
  const k = KS[i];

  // ---- k strip: labels, the gap before 27, the current-k underline, the median-count marks ----
  MX.text(ctx, 'k', px(325), STRIP_Y - px(2), { size: 40, weight: 600, color: PAL.ink, alpha: a, group: 'strip' });
  KS.forEach((kk, j) => MX.text(ctx, String(kk), SLOT_X[j], STRIP_Y, { size: 32, weight: j === i ? 700 : 500, mono: true,
    color: PAL.ink, align: 'center', alpha: a, group: 'strip' }));
  ctx.save(); ctx.globalAlpha *= a; ctx.fillStyle = PAL.ink;
  for (let d = -1; d <= 1; d++) { ctx.beginPath(); ctx.arc(GAP_X + d * px(16), STRIP_Y + px(26), px(3.5), 0, 2 * Math.PI); ctx.fill(); }
  ctx.restore();
  const prevX = SLOT_X[Math.max(0, i - 1)], curX = SLOT_X[i];
  const ux = i === 0 ? curX : prevX + (curX - prevX) * MX.win(t, STEP_T[i], STEP_T[i] + 0.35);
  ctx.save(); ctx.globalAlpha *= a; ctx.fillStyle = PAL.ink;
  MX.roundRect(ctx, ux - px(26), STRIP_Y + px(50), px(52), px(7), px(3.5)).fill(); ctx.restore();
  for (const P of PANELS) {
    const j = KS.indexOf(P.mark);
    if (t < STEP_T[j]) continue;
    const g = MX.win(t, STEP_T[j], STEP_T[j] + 0.4, 'outBack');
    tri(ctx, SLOT_X[j], STRIP_Y - px(44), px(30) * g, px(26) * g, P.color, a);
  }

  // ---- two panels ----
  for (const P of PANELS) {
    const x0 = P.x + SYM_W, X = v => x0 + SCALE_W * Math.min(v, XMAX) / XMAX;
    const from = P.d[KS[Math.max(0, i - 1)]], to = P.d[k];
    const med = lerpArr(from.med, to.med, u), p95 = lerpArr(from.p95, to.p95, u);

    // % of repeats whose criteria hold at k (switches with the step), in the panel colour.
    MX.text(ctx, to.hold + '%', x0 + SCALE_W, px(276), { size: 52, weight: 700, mono: true, color: P.color, align: 'right',
      alpha: a, group: 'hold-' + P.strat });

    // Grid at 0, 2, 3; the tolerance line at 1 in ink; the axis and its ticks.
    ctx.save(); ctx.globalAlpha *= a; ctx.strokeStyle = PAL.grid; ctx.lineWidth = px(2);
    for (const v of [0, 2, 3]) { ctx.beginPath(); ctx.moveTo(X(v), ROW_Y[0] - px(40)); ctx.lineTo(X(v), AXIS_Y); ctx.stroke(); }
    ctx.beginPath(); ctx.moveTo(x0, AXIS_Y); ctx.lineTo(x0 + SCALE_W, AXIS_Y); ctx.stroke();
    ctx.restore();
    for (const v of [0, 1, 2, 3])
      MX.text(ctx, String(v), X(v), AXIS_Y + px(12), { size: 28, weight: v === 1 ? 700 : 500, mono: true, color: PAL.ink,
        align: 'center', alpha: a, group: 'axis-' + P.strat });

    // Symbols, bars (median) and whiskers (95th percentile).
    const sym = [['α', ''], ['E', ''], ['T', 'b'], ['s', '']];
    ROW_Y.forEach((cy, r) => {
      const [main, sub] = sym[r];
      const b = MX.text(ctx, main, P.x + px(8), cy - px(40) * 0.65, { size: 40, weight: 600, color: PAL.ink, alpha: a, group: 'sym-' + P.strat + r });
      if (sub) MX.text(ctx, sub, b.x + b.w + px(3), cy - px(2), { size: 26, weight: 600, color: PAL.ink, alpha: a, group: 'sym-' + P.strat + r });
      ctx.save(); ctx.globalAlpha *= a;
      ctx.fillStyle = P.color;
      MX.roundRect(ctx, x0, cy - BAR_H / 2, Math.max(0, X(med[r]) - x0), BAR_H, px(4)).fill();
      ctx.restore();
    });
    // The tolerance line at 1, drawn over the bars with a background-coloured halo so it stays visible across them.
    ctx.save(); ctx.globalAlpha *= a; ctx.lineCap = 'butt';
    ctx.strokeStyle = S.bg; ctx.lineWidth = px(10);
    ctx.beginPath(); ctx.moveTo(X(1), ROW_Y[0] - px(52)); ctx.lineTo(X(1), AXIS_Y + px(6)); ctx.stroke();
    ctx.strokeStyle = PAL.ink; ctx.lineWidth = px(3.5);
    ctx.beginPath(); ctx.moveTo(X(1), ROW_Y[0] - px(52)); ctx.lineTo(X(1), AXIS_Y + px(6)); ctx.stroke();
    ctx.restore();
    // Whiskers to the 95th percentile, over the line so one that crosses it stays continuous.
    ROW_Y.forEach((cy, r) => {
      if (!(p95[r] > med[r] + 1e-9)) return;
      ctx.save(); ctx.globalAlpha *= a; ctx.strokeStyle = P.color; ctx.lineWidth = px(3);
      ctx.beginPath(); ctx.moveTo(X(med[r]), cy); ctx.lineTo(X(p95[r]), cy);
      ctx.moveTo(X(p95[r]), cy - px(13)); ctx.lineTo(X(p95[r]), cy + px(13)); ctx.stroke();
      ctx.restore();
    });
  }
});
