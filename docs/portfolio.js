const measurements = [
  {
    "pdb": "4GU5",
    "site": "A",
    "residue": "W420",
    "ring_SASA_A2": "0.0314486514593728",
    "preceding_ring_gap_A": "4.45484724766181"
  },
  {
    "pdb": "4GU5",
    "site": "B",
    "residue": "W397",
    "ring_SASA_A2": "0.0",
    "preceding_ring_gap_A": "4.697280170481633"
  },
  {
    "pdb": "4GU5",
    "site": "C",
    "residue": "W342",
    "ring_SASA_A2": "0.0628973029187456",
    "preceding_ring_gap_A": "3.6719165295523815"
  },
  {
    "pdb": "4GU5",
    "site": "D",
    "residue": "W394",
    "ring_SASA_A2": "20.73645046540852",
    "preceding_ring_gap_A": "3.4769344256111583"
  },
  {
    "pdb": "6PU0",
    "site": "A",
    "residue": "W395",
    "ring_SASA_A2": "0.0",
    "preceding_ring_gap_A": "3.981998242089016"
  },
  {
    "pdb": "6PU0",
    "site": "B",
    "residue": "W372",
    "ring_SASA_A2": "0.0",
    "preceding_ring_gap_A": "5.040001289682375"
  },
  {
    "pdb": "6PU0",
    "site": "C",
    "residue": "W318",
    "ring_SASA_A2": "3.2077624488560272",
    "preceding_ring_gap_A": "3.883057815691133"
  },
  {
    "pdb": "6PU0",
    "site": "D",
    "residue": "W369",
    "ring_SASA_A2": "6.516031318934323",
    "preceding_ring_gap_A": "3.775070992709941"
  }
];
const options = {
  area: { field: 'ring_SASA_A2', title: 'Solvent-accessible ring area (Å²)', max: 22,
    caption: 'Estimated with a 1.4 Å probe using chain A and its FAD. Each bar is one ring in one deposited structure.' },
  gap: { field: 'preceding_ring_gap_A', title: 'Minimum gap to the preceding ring (Å)', max: 5.5,
    caption: 'Each gap is the shortest distance between ring atoms at consecutive sites. For site A the preceding ring belongs to FAD.' }
};
function showMeasurement(key) {
  const metric = options[key];
  document.querySelector('#chart-title').textContent = metric.title;
  document.querySelector('#chart-caption').textContent = metric.caption;
  for (const button of document.querySelectorAll('.toggle button')) {
    button.setAttribute('aria-pressed', String(button.id === key));
  }
  const rows = document.querySelector('#chart-rows');
  rows.replaceChildren();
  for (const site of ['A','B','C','D']) {
    const row = document.createElement('div');
    row.className = 'chartrow';
    const label = document.createElement('strong');
    label.textContent = 'Site ' + site;
    row.append(label);
    const bars = document.createElement('div');
    for (const [pdb, color, animal] of [['6PU0','pig','Pigeon'],['4GU5','fly','Fly']]) {
      const item = measurements.find(item => item.pdb === pdb && item.site === site);
      const value = Number(item[metric.field]);
      const observation = document.createElement('div');
      observation.className = 'obs';
      const residue = document.createElement('span');
      residue.textContent = item.residue;
      residue.setAttribute('aria-label', animal + ' ' + item.residue);
      const track = document.createElement('span');
      track.className = 'track';
      const bar = document.createElement('span');
      bar.className = 'bar ' + color;
      bar.style.width = (100 * value / metric.max) + '%';
      track.append(bar);
      const number = document.createElement('strong');
      number.textContent = value.toFixed(2);
      observation.append(residue, track, number);
      bars.append(observation);
    }
    row.append(bars);
    rows.append(row);
  }
}
for (const key of Object.keys(options)) {
  document.getElementById(key).addEventListener('click',() => showMeasurement(key));
}
showMeasurement('area');
