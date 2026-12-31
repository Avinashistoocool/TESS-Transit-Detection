'use strict';
(() => {
  const grid = document.getElementById('recovery-grid'), panel = document.getElementById('cell-details');
  if (!grid || !panel) return;
  const pct = n => n == null ? '—' : (n*100).toFixed(1)+'%';
  const interval = (a,b) => a == null ? 'Not estimable' : pct(a)+' – '+pct(b);
  const number = n => n == null ? '—' : Number(n).toFixed(2);
  const by = (data,r,p) => data.grid.find(cell=>cell.radius===r && cell.period===p);
  function show(data,r,p) {
    const cell=by(data,r,p); if(!cell)return;
    grid.querySelectorAll('button').forEach(button=>button.setAttribute('aria-pressed',String(+button.dataset.radius===r && +button.dataset.period===p)));
    const trials=data.trials.filter(t=>t.radius===r && t.period===p);
    const matched=trials.filter(t=>t.recovered).length, accepted=trials.filter(t=>t.accepted && !t.recovered).length;
    const row=panel.querySelector('[data-cell]');row.textContent=`${r} R⊕ / ${p} d`;
    panel.querySelector('[data-fraction]').textContent=`${cell.recovered} / ${cell.trials} recovered (${pct(cell.recovery)})`;
    panel.querySelector('[data-interval]').textContent=interval(cell.interval_low,cell.interval_high);
    panel.querySelector('[data-observed]').textContent=`${cell.observable} / ${cell.trials} observable; ${cell.observed_transits} qualifying transits in total`;
    panel.querySelector('[data-geometry]').textContent=`${pct(cell.geometric_probability)} geometric prior (not multiplied into recovery)`;
    panel.querySelector('[data-null]').textContent=`${data.null.false_positives} / ${data.null.trials} null false positives; Wilson 95% ${interval(data.null.interval_low,data.null.interval_high)}`;
    let explanation='';
    if(cell.recovered===cell.trials) explanation='All four injected trials matched in this synthetic run. The 95% interval remains wide; this is not proof of 100% real-world completeness.';
    else if(cell.recovered===0) explanation='No trial matched both the injected period and epoch. All four trials were still observable. A zero is not an empty cell and does not establish zero sensitivity.';
    else explanation='Some trials matched; others did not. Recovery depends on trial-specific epoch and impact, noise, the search and matching tolerances, not just radius and period.';
    if(accepted) explanation+=` ${accepted} non-recovered trial(s) passed the SNR threshold but did not match the injected signal; an accepted candidate is not automatically a recovery.`;
    if(matched===0 && accepted===0) explanation+=' No trial passed the detection threshold in this cell.';
    panel.querySelector('[data-explanation]').textContent=explanation;
    const body=panel.querySelector('tbody');body.replaceChildren();
    for(const t of trials) {const tr=document.createElement('tr');for(const v of [t.trial+1,t.observed_transits,t.snr==null?'—':number(t.snr),t.accepted?'Yes':'No',t.recovered?'Yes':'No']){const td=document.createElement('td');td.textContent=v;tr.appendChild(td);}body.appendChild(tr);}
  }
  const dataScript=document.getElementById('recovery-data');
  let data;
  try {data=JSON.parse(dataScript.textContent);} catch(error) {panel.querySelector('[data-explanation]').textContent='Recovery data could not be read. The static heatmap and captions remain available.';return;}
  for(const row of data.grid) {
    const button=document.createElement('button');button.type='button';button.className='recovery-cell';button.style.gridColumn=String([2,5,9].indexOf(row.period)+2);button.style.gridRow=String([1,2,4].indexOf(row.radius)+2);button.dataset.radius=row.radius;button.dataset.period=row.period;button.style.setProperty('--recovery',row.recovery);button.textContent=`${row.recovered}/${row.trials}`;button.setAttribute('aria-label',`${row.radius} Earth radii, ${row.period} days: ${row.recovered} of ${row.trials} recovered`);button.setAttribute('aria-pressed','false');button.addEventListener('click',()=>show(data,row.radius,row.period));button.addEventListener('keydown',event=>{const order=[...grid.querySelectorAll('button')],i=order.indexOf(button);const moves={ArrowRight:1,ArrowLeft:-1,ArrowDown:3,ArrowUp:-3};if(event.key in moves){event.preventDefault();const target=order[(i+moves[event.key]+order.length)%order.length];target.focus();target.click();}});grid.appendChild(button);
  }
  grid.hidden=false;panel.hidden=false;show(data,4,9);
})();
