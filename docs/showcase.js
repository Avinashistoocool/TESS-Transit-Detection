'use strict';
(() => {
  const visual = document.querySelector('.hero-visual');
  const stage = document.getElementById('orbit-stage');
  const button = document.getElementById('motion-toggle');
  if (!visual || !stage || !button) return;
  const motion = window.matchMedia('(prefers-reduced-motion: reduce)');
  const finePointer = window.matchMedia('(hover: hover) and (pointer: fine)');
  let paused = motion.matches;
  function render() {
    visual.classList.toggle('paused', paused);
    button.textContent = paused ? 'Play motion' : 'Pause motion';
    button.setAttribute('aria-pressed', String(paused));
    button.hidden = motion.matches;
  }
  button.addEventListener('click', () => { paused = !paused; render(); });
  if (motion.addEventListener) motion.addEventListener('change', () => { paused = motion.matches; render(); });
  if (finePointer.matches) {
    visual.addEventListener('pointermove', (event) => {
      if (motion.matches || paused) return;
      const rect = visual.getBoundingClientRect();
      const x = ((event.clientX - rect.left) / rect.width - .5) * 12;
      const y = ((event.clientY - rect.top) / rect.height - .5) * 8;
      stage.style.setProperty('--tilt-y', `${x}deg`);
      stage.style.setProperty('--tilt-x', `${y}deg`);
    });
    visual.addEventListener('pointerleave', () => {
      stage.style.setProperty('--tilt-y', '0deg');
      stage.style.setProperty('--tilt-x', '0deg');
    });
  }
  render();
})();
