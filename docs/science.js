'use strict';
(() => {
  const R = 0.0091577;
  const clamp = (v, low, high) => Math.max(low, Math.min(high, v));
  const wrap = v => ((v + .5) % 1 + 1) % 1 - .5;
  function overlap(d, k) {
    if (d >= 1 + k) return 0;
    if (d <= 1 - k) return k*k;
    const a = Math.acos(clamp((d*d + 1 - k*k)/(2*d), -1, 1));
    const b = Math.acos(clamp((d*d + k*k - 1)/(2*d*k), -1, 1));
    const term = (-d+1+k)*(d+1-k)*(d-1+k)*(d+1+k);
    return (a + k*k*b - .5*Math.sqrt(Math.max(term, 0)))/Math.PI;
  }
  function model(radius, period, impact, phase) {
    const k = radius*R, duration = .12, half = duration/2;
    const x = Math.abs(wrap(phase))*period;
    const a = Math.pow(2942.2062175044193 * period*period/(4*Math.PI*Math.PI), 1/3);
    const geometric = Math.min(1, (1+k)/a);
    const denominator = Math.sqrt(Math.max(1e-12, (1+k)**2-impact**2));
    const distance = Math.sqrt(impact*impact + (Math.min(x/half, 1)*denominator)**2);
    const depth = overlap(distance, k);
    return {k, duration, half, x, depth, a, geometric, distance, transit: x < half && impact < 1+k};
  }
  const $ = id => document.getElementById(id);
  const canvas = $('orbit-canvas'), chart = $('light-chart');
  const radius = $('radius'), period = $('period'), impact = $('impact'), scrub = $('scrub');
  const play = $('play'), reset = $('reset'), motion = window.matchMedia('(prefers-reduced-motion: reduce)');
  if (!canvas || !chart || !radius || !period || !impact || !scrub) return;
  let phase = 0, playing = !motion.matches, last = 0, frame = 0;
  const state = () => ({radius: +radius.value, period: +period.value, impact: +impact.value});
  function position(t) {
    const p = wrap(t)*Math.PI*2;
    return {x: Math.sin(p), z: Math.cos(p)};
  }
  function size(canvas) {
    const rect = canvas.getBoundingClientRect(), dpr = window.devicePixelRatio || 1;
    const width = Math.max(1, rect.width), height = Math.max(1, rect.height);
    if (canvas.width !== Math.round(width*dpr) || canvas.height !== Math.round(height*dpr)) {
      canvas.width = Math.round(width*dpr); canvas.height = Math.round(height*dpr);
    }
    const ctx = canvas.getContext('2d');
    ctx.setTransform(dpr,0,0,dpr,0,0); ctx.clearRect(0,0,width,height);
    return {ctx,width,height};
  }
  function orbit(t) {
    const {ctx,width:w,height:h} = size(canvas), p = state();
    const cx=w*.5, cy=h*.48, scale=Math.min(w*.38,h*.36), tilt=.53, star= Math.min(w,h)*.135;
    const project = (x,z) => ({x:cx+x*scale, y:cy+z*scale*tilt});
    const ring = (front) => {
      ctx.beginPath();
      for(let i=0;i<=160;i++) { const a=(front ? 0 : -Math.PI)+i/160*Math.PI; const q=project(Math.cos(a),Math.sin(a)); if(i===0)ctx.moveTo(q.x,q.y);else ctx.lineTo(q.x,q.y); }
      ctx.strokeStyle=front?'#79e1ed':'#526d8e'; ctx.lineWidth=1; ctx.setLineDash(front?[]:[4,6]); ctx.stroke(); ctx.setLineDash([]);
    };
    const stars = [[.12,.22],[.28,.14],[.68,.17],[.85,.3],[.72,.79],[.22,.76],[.54,.85],[.87,.65]];
    for(const [x,y] of stars) { ctx.fillStyle='#9db8e1';ctx.beginPath();ctx.arc(w*x,h*y,1,0,Math.PI*2);ctx.fill(); }
    ring(false);
    const glow=ctx.createRadialGradient(cx,cy,star*.3,cx,cy,star*2.5);glow.addColorStop(0,'#ffae7055');glow.addColorStop(.5,'#ff704827');glow.addColorStop(1,'#ff704800');ctx.fillStyle=glow;ctx.beginPath();ctx.arc(cx,cy,star*2.5,0,Math.PI*2);ctx.fill();
    const pos=position(t), q=project(pos.x,pos.z);
    q.y += p.impact*star*.68;
    if (pos.z < 0) drawPlanet(q, p.radius, star, ctx);
    const grad=ctx.createRadialGradient(cx-star*.3,cy-star*.3,2,cx,cy,star);grad.addColorStop(0,'#fff5c4');grad.addColorStop(.25,'#ffd48b');grad.addColorStop(.6,'#ff9b62');grad.addColorStop(1,'#b64e4b');ctx.fillStyle=grad;ctx.beginPath();ctx.arc(cx,cy,star,0,Math.PI*2);ctx.fill();
    ring(true);
    if (pos.z >= 0) drawPlanet(q,p.radius,star,ctx);
    ctx.fillStyle='#9db8e1';ctx.font='10px system-ui';ctx.fillText('OBSERVER →',w*.07,h*.9);ctx.fillText('ORBIT / NOT TO SCALE',w*.60,h*.9);
  }
  function drawPlanet(q,radius,star,ctx) {
    const r=Math.max(5,star*.09*Math.sqrt(radius/2));
    const grad=ctx.createRadialGradient(q.x-r*.4,q.y-r*.4,1,q.x,q.y,r);grad.addColorStop(0,'#abf5ff');grad.addColorStop(.4,'#67bfdc');grad.addColorStop(1,'#203b70');ctx.fillStyle=grad;ctx.beginPath();ctx.arc(q.x,q.y,r,0,Math.PI*2);ctx.fill();ctx.strokeStyle='#8ce7ff';ctx.lineWidth=1;ctx.stroke();
  }
  function light(t) {
    const {ctx,width:w,height:h} = size(chart), p=state(), m=model(p.radius,p.period,p.impact,t);
    const left=36, right=w-12, top=16, bottom=h-31, range=.006;
    const y = d => top+(range-d)/range*(bottom-top);
    ctx.font='10px system-ui';ctx.fillStyle='#a8b4ca';ctx.textAlign='left';
    for (const d of [0,.003,.006]) {const yy=y(d);ctx.strokeStyle='#263651';ctx.beginPath();ctx.moveTo(left,yy);ctx.lineTo(right,yy);ctx.stroke();ctx.fillText((1-d).toFixed(3),2,yy+3);}
    const x = phase => left+(phase+.5)*(right-left);
    for(const v of [-.5,-.25,0,.25,.5]) {const xx=x(v);ctx.strokeStyle='#263651';ctx.beginPath();ctx.moveTo(xx,top);ctx.lineTo(xx,bottom);ctx.stroke();ctx.fillText((v*p.period).toFixed(1),Math.max(2,xx-8),h-11);}
    const duration=p.period ? m.duration/p.period : 0;
    if(duration<1) {ctx.fillStyle='#ff8f7920';ctx.fillRect(x(-duration/2),top,x(duration/2)-x(-duration/2),bottom-top);}
    ctx.beginPath();
    for(let i=0;i<=360;i++) {const phase=i/360-.5;const d=model(p.radius,p.period,p.impact,phase).depth;const xx=x(phase), yy=y(d);if(i===0)ctx.moveTo(xx,yy);else ctx.lineTo(xx,yy);}
    ctx.strokeStyle='#79e1ed';ctx.lineWidth=2;ctx.stroke();
    const xx=x(wrap(t)), yy=y(m.depth);ctx.strokeStyle='#ff8f79';ctx.setLineDash([3,4]);ctx.beginPath();ctx.moveTo(xx,top);ctx.lineTo(xx,bottom);ctx.stroke();ctx.setLineDash([]);ctx.fillStyle='#ff8f79';ctx.beginPath();ctx.arc(xx,yy,4,0,Math.PI*2);ctx.fill();
  }
  function render() {
    const p=state(), m=model(p.radius,p.period,p.impact,phase);
    $('radius-value').textContent=p.radius.toFixed(1)+' R⊕';$('period-value').textContent=p.period.toFixed(1)+' d';$('impact-value').textContent=p.impact.toFixed(2);
    $('flux').textContent=(1-m.depth).toFixed(6);$('depth').textContent=(m.depth*1e6).toFixed(0)+' ppm';$('duration').textContent=m.duration.toFixed(2)+' d ('+(m.duration*24).toFixed(1)+' h)';$('geometry').textContent=(m.geometric*100).toFixed(2)+'%';$('transit-status').textContent=m.transit?'IN TRANSIT':'OUT OF TRANSIT';
    scrub.value=String(Math.round(wrap(phase)*1000));$('time').textContent=(wrap(phase)*p.period).toFixed(3)+' d from transit center';
    orbit(phase);light(phase);
  }
  function tick(time) {if(playing && last) {phase=wrap(phase+Math.min((time-last)/1000,.1)*.08);render();} last=time;frame=requestAnimationFrame(tick);}
  function setPlaying(value) {playing=value;play.textContent=playing?'Pause':'Play';play.setAttribute('aria-pressed',String(playing));if(!playing) last=0;}
  for (const input of [radius,period,impact]) input.addEventListener('input',render);
  scrub.addEventListener('input',()=>{phase=+scrub.value/1000;setPlaying(false);render();});
  play.addEventListener('click',()=>setPlaying(!playing));
  reset.addEventListener('click',()=>{radius.value='2';period.value='5';impact.value='0.3';phase=0;setPlaying(false);render();});
  if(motion.addEventListener) motion.addEventListener('change',()=>setPlaying(!motion.matches));
  if('ResizeObserver' in window) {const observer=new ResizeObserver(render);observer.observe(canvas);observer.observe(chart);} else window.addEventListener('resize',render);
  setPlaying(playing);render();frame=requestAnimationFrame(tick);
  window.addEventListener('pagehide',()=>cancelAnimationFrame(frame));
})();
