"use strict";

window.updateResidueError = function updateResidueError(system, row) {
  let index = 0;
  let dist = -1;
  for (let i = 0; i < row.actual.length; i++) {
    const [x, y, z] = row.actual[i];
    const [a, b, c] = row.predicted[i];
    const gap = Math.hypot(x-a, y-b, z-c);
    if (gap > dist) {
      index = i;
      dist = gap;
    }
  }
  const residue = window.FORECASTS[system].residueLabels[index];
  document.getElementById("residue-error").textContent =
    "Largest forecast offset · " + residue + " Cα · " + dist.toFixed(2) + " Å";
  return {index, residue, dist, actual:row.actual[index], predicted:row.predicted[index]};
};
