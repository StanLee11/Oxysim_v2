/**
 * OxySim v2.0 – Advanced Silicon Oxidation Simulator
 * Physics: Deal-Grove (1965) + Massoud (1985) models
 * Visualization: Three.js 3D cross-section + Canvas 2D wafer top view
 * Charts: Chart.js thickness, growth rate, model comparison
 */

// ═══════════════════════════════════════════════════════════════
// PART 1: PHYSICAL CONSTANTS & PARAMETERS
// ═══════════════════════════════════════════════════════════════

const kB = 8.617e-5; // Boltzmann constant (eV/K)

const DEAL_GROVE = {
  dry: {
    B0: 772,        // µm²/hr (parabolic pre-exponential)
    Ea_B: 1.23,     // eV
    BA0: { '111': 6.23e6, '100': 3.71e6, '110': 5.38e6 }, // µm/hr
    Ea_BA: 2.00,    // eV
    xi_default: 0.025 // µm (native oxide on bare wafer)
  },
  wet: {
    B0: 386,        // µm²/hr
    Ea_B: 0.78,     // eV
    BA0: { '111': 1.63e8, '100': 9.70e7, '110': 1.41e8 }, // µm/hr
    Ea_BA: 2.05,    // eV
    xi_default: 0.0
  }
};

const MASSOUD = {
  C1_0: 2.49e7,  // µm/hr (pre-exponential for C1)
  Ea_C1: 2.18,   // eV
  C2_0: 1.17e3,  // µm/hr
  Ea_C2: 1.30,   // eV
  L1: 0.001,     // µm (1 nm)
  L2: 0.007      // µm (7 nm)
};

// SiO₂ thin-film interference color chart
const OXIDE_COLORS = [
  { nm: 0, hex: '#D3D3D3', name: 'Silicon (bare)' },
  { nm: 50, hex: '#D2B48C', name: 'Tan' },
  { nm: 75, hex: '#8B4513', name: 'Brown' },
  { nm: 100, hex: '#4B0082', name: 'Dark violet' },
  { nm: 125, hex: '#4169E1', name: 'Royal blue' },
  { nm: 150, hex: '#87CEEB', name: 'Light blue' },
  { nm: 175, hex: '#9ACD32', name: 'Yellow-green' },
  { nm: 200, hex: '#FFD700', name: 'Yellow-gold' },
  { nm: 225, hex: '#FFA500', name: 'Orange' },
  { nm: 250, hex: '#FF4500', name: 'Red-orange' },
  { nm: 275, hex: '#C71585', name: 'Red-violet' },
  { nm: 300, hex: '#0000CD', name: 'Blue' },
  { nm: 350, hex: '#32CD32', name: 'Green' },
  { nm: 400, hex: '#FFD700', name: 'Yellow-orange' },
  { nm: 450, hex: '#DA70D6', name: 'Violet' },
  { nm: 500, hex: '#20B2AA', name: 'Blue-green' },
  { nm: 550, hex: '#9ACD32', name: 'Green' },
  { nm: 600, hex: '#FFD700', name: 'Yellow' }
];

// ═══════════════════════════════════════════════════════════════
// PART 2: PHYSICS ENGINE
// ═══════════════════════════════════════════════════════════════

function arrhenius(D0, Ea, T_K) {
  return D0 * Math.exp(-Ea / (kB * T_K));
}

function calcDealGroveParams(tempC, oxType, orient, xi, pressure) {
  const T = tempC + 273.15;
  const p = DEAL_GROVE[oxType];
  const B_raw = arrhenius(p.B0, p.Ea_B, T);
  const BA_raw = arrhenius(p.BA0[orient], p.Ea_BA, T);
  const B = B_raw * pressure;     // B scales linearly with pressure
  const BA = BA_raw * pressure;   // B/A scales linearly with pressure
  const A = B / BA;
  const x_i = (xi > 0) ? xi : p.xi_default;
  const tau = (x_i * x_i + A * x_i) / B;
  return { B, BA, A, tau, T, x_i, B0: p.B0, Ea_B: p.Ea_B, BA0: p.BA0[orient], Ea_BA: p.Ea_BA };
}

function dealGroveThickness(t, B, A, tau) {
  const tt = t + tau;
  if (tt <= 0) return 0;
  if (A === 0) return Math.sqrt(B * tt);
  return (A / 2) * (Math.sqrt(1 + (4 * B * tt) / (A * A)) - 1);
}

function massoudRK4(tempC, orient, xi, pressure, tMax, numPoints) {
  const T = tempC + 273.15;
  const p = DEAL_GROVE.dry;
  const B = arrhenius(p.B0, p.Ea_B, T) * pressure;
  const BA = arrhenius(p.BA0[orient], p.Ea_BA, T) * pressure;
  const A = B / BA;
  const C1 = arrhenius(MASSOUD.C1_0, MASSOUD.Ea_C1, T);
  const C2 = arrhenius(MASSOUD.C2_0, MASSOUD.Ea_C2, T);
  const L1 = MASSOUD.L1, L2 = MASSOUD.L2;
  const x_i = (xi > 0) ? xi : p.xi_default;

  const dxdt = (x) => {
    const dg = B / (A + 2 * x);
    const m1 = C1 * Math.exp(-x / L1);
    const m2 = C2 * Math.exp(-x / L2);
    return dg + m1 + m2;
  };

  const dt = tMax / numPoints;
  const times = [0], thicknesses = [x_i], rates = [dxdt(x_i)];
  let x = x_i;

  for (let i = 1; i <= numPoints; i++) {
    const k1 = dt * dxdt(x);
    const k2 = dt * dxdt(x + k1 / 2);
    const k3 = dt * dxdt(x + k2 / 2);
    const k4 = dt * dxdt(x + k3);
    x += (k1 + 2 * k2 + 2 * k3 + k4) / 6;
    if (x < 0) x = 0;
    times.push(i * dt);
    thicknesses.push(x);
    rates.push(dxdt(x));
  }
  return {
    times, thicknesses, rates, B, BA, A, T,
    B0: p.B0, Ea_B: p.Ea_B, BA0: p.BA0[orient], Ea_BA: p.Ea_BA
  };
}

function generateDealGroveCurve(dgParams, maxTime, numPoints = 300) {
  const { B, A, tau } = dgParams;
  const times = [], thicknesses = [], rates = [];
  for (let i = 0; i <= numPoints; i++) {
    const t = (maxTime * i) / numPoints;
    const x = dealGroveThickness(t, B, A, tau);
    times.push(t);
    thicknesses.push(x);
    // Numerical derivative for rate
    const dt = 0.0001;
    const x2 = dealGroveThickness(t + dt, B, A, tau);
    rates.push((x2 - x) / dt);
  }
  return { times, thicknesses, rates };
}

function generateMultiStageCurve(stages, initOxide, model, orient, pressure) {
  let currentOxide = initOxide;
  let cumulativeTime = 0;
  const allTimes = [], allThicknesses = [], allRates = [];
  const stageResults = [];
  const pointsPerStage = 200;

  for (let s = 0; s < stages.length; s++) {
    const st = stages[s];
    const tempC = st.temp;
    const oxType = st.oxType;
    const duration = st.duration;
    let stageTimes, stageThicknesses, stageRates, stageParams;

    if (model === 'massoud' && oxType === 'dry') {
      const res = massoudRK4(tempC, orient, currentOxide, pressure, duration, pointsPerStage);
      stageTimes = res.times;
      stageThicknesses = res.thicknesses;
      stageRates = res.rates;
      stageParams = { B: res.B, BA: res.BA, A: res.A, T: res.T };
    } else {
      const dgP = calcDealGroveParams(tempC, oxType, orient, currentOxide, pressure);
      const curve = generateDealGroveCurve(dgP, duration, pointsPerStage);
      stageTimes = curve.times;
      stageThicknesses = curve.thicknesses;
      stageRates = curve.rates;
      stageParams = dgP;
    }

    const startThickness = stageThicknesses[0];
    const endThickness = stageThicknesses[stageThicknesses.length - 1];

    for (let i = (s === 0 ? 0 : 1); i < stageTimes.length; i++) {
      allTimes.push(cumulativeTime + stageTimes[i]);
      allThicknesses.push(stageThicknesses[i]);
      allRates.push(stageRates[i]);
    }

    stageResults.push({
      stage: s + 1, temp: tempC, oxType, duration,
      startThickness, endThickness, params: stageParams
    });

    currentOxide = endThickness;
    cumulativeTime += duration;
  }

  return { times: allTimes, thicknesses: allThicknesses, rates: allRates, stageResults };
}

// ═══════════════════════════════════════════════════════════════
// PART 3: OXIDE COLOR MAPPING
// ═══════════════════════════════════════════════════════════════

function hexToRgb(hex) {
  const r = parseInt(hex.slice(1, 3), 16);
  const g = parseInt(hex.slice(3, 5), 16);
  const b = parseInt(hex.slice(5, 7), 16);
  return { r, g, b };
}

function rgbToHex(r, g, b) {
  return '#' + [r, g, b].map(v => Math.round(Math.max(0, Math.min(255, v))).toString(16).padStart(2, '0')).join('');
}

function getOxideColor(thickness_nm) {
  const nm = Math.max(0, thickness_nm);
  // Colors cycle after ~1000 nm
  const cycled = nm > 1000 ? (nm % 1000) : nm;

  let lower = OXIDE_COLORS[0], upper = OXIDE_COLORS[OXIDE_COLORS.length - 1];
  for (let i = 0; i < OXIDE_COLORS.length - 1; i++) {
    if (cycled >= OXIDE_COLORS[i].nm && cycled <= OXIDE_COLORS[i + 1].nm) {
      lower = OXIDE_COLORS[i];
      upper = OXIDE_COLORS[i + 1];
      break;
    }
  }

  const range = upper.nm - lower.nm;
  const frac = range > 0 ? (cycled - lower.nm) / range : 0;
  const c1 = hexToRgb(lower.hex), c2 = hexToRgb(upper.hex);
  const r = c1.r + (c2.r - c1.r) * frac;
  const g = c1.g + (c2.g - c1.g) * frac;
  const b = c1.b + (c2.b - c1.b) * frac;

  // Find closest named color
  let closestName = lower.name;
  if (frac > 0.5) closestName = upper.name;

  return { hex: rgbToHex(r, g, b), name: closestName, r, g, b };
}

function getGrowthRegime(thickness_um, A) {
  if (A <= 0) return { regime: 'parabolic', label: 'Parabolic (diffusion-limited)' };
  const ratio = thickness_um / A;
  if (ratio < 0.3) return { regime: 'linear', label: 'Linear (reaction-limited)' };
  if (ratio > 3) return { regime: 'parabolic', label: 'Parabolic (diffusion-limited)' };
  return { regime: 'transition', label: 'Transition regime' };
}

// ═══════════════════════════════════════════════════════════════
// PART 4: THREE.JS 3D CROSS-SECTION VISUALIZATION
// ═══════════════════════════════════════════════════════════════

let scene, camera, renderer, waferGroup;
let siMesh, sio2Mesh, originalSurfaceLine, laserMesh, molecules = [];
let threejsInited = false, threejsAnimId = null;
let mouseDown = false, lastMouseX = 0, lastMouseY = 0;
let rotY = 0.4, rotX = -0.25;

function initThreeScene() {
  const container = document.getElementById('crossSectionContainer');
  const w = container.clientWidth, h = container.clientHeight;

  scene = new THREE.Scene();
  scene.background = new THREE.Color(0xe2e8f0);
  scene.fog = new THREE.Fog(0xe2e8f0, 22, 45);

  camera = new THREE.PerspectiveCamera(35, w / h, 0.1, 100);
  camera.position.set(10, 6, 10);
  camera.lookAt(0, 0, 0);

  renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true });
  renderer.setSize(w, h);
  renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
  renderer.shadowMap.enabled = true;
  container.appendChild(renderer.domElement);

  // Lighting (brighter for light theme)
  const ambLight = new THREE.AmbientLight(0xc0c8e0, 0.8);
  scene.add(ambLight);
  const dirLight = new THREE.DirectionalLight(0xffffff, 1.0);
  dirLight.position.set(5, 8, 5);
  dirLight.castShadow = true;
  scene.add(dirLight);
  const fillLight = new THREE.DirectionalLight(0x8888cc, 0.4);
  fillLight.position.set(-5, 3, -5);
  scene.add(fillLight);

  waferGroup = new THREE.Group();
  scene.add(waferGroup);

  // Si substrate (darker gray for contrast on light bg)
  const siGeo = new THREE.CylinderGeometry(4.5, 4.5, 3, 64);
  const siMat = new THREE.MeshPhongMaterial({
    color: 0x606878, specular: 0x334455, shininess: 40
  });
  siMesh = new THREE.Mesh(siGeo, siMat);
  siMesh.position.y = -1.5;
  siMesh.receiveShadow = true;
  waferGroup.add(siMesh);

  // SiO2 layer (initially thin)
  const sio2Geo = new THREE.CylinderGeometry(4.5, 4.5, 0.01, 64);
  const sio2Mat = new THREE.MeshPhongMaterial({
    color: 0xc0c0c0, specular: 0x444444, shininess: 60,
    transparent: true, opacity: 0.85
  });
  sio2Mesh = new THREE.Mesh(sio2Geo, sio2Mat);
  sio2Mesh.position.y = 0.005;
  sio2Mesh.castShadow = true;
  waferGroup.add(sio2Mesh);

  // Laser scanner
  const laserGeo = new THREE.BoxGeometry(9.2, 0.03, 0.03);
  const laserMat = new THREE.MeshBasicMaterial({ color: 0xff3333, transparent: true, opacity: 0.8 });
  laserMesh = new THREE.Mesh(laserGeo, laserMat);
  laserMesh.position.y = 0.02;
  laserMesh.position.z = -5.0;
  waferGroup.add(laserMesh);

  // Original surface reference line (ring for wafer)
  const lineGeo = new THREE.RingGeometry(4.5, 4.55, 64);
  const lineMat = new THREE.MeshBasicMaterial({ color: 0xf59e0b, side: THREE.DoubleSide });
  originalSurfaceLine = new THREE.Mesh(lineGeo, lineMat);
  originalSurfaceLine.rotation.x = -Math.PI / 2;
  waferGroup.add(originalSurfaceLine);

  // Grid helper (subtle for light theme)
  const gridHelper = new THREE.GridHelper(16, 16, 0xc0c8d8, 0xd8dfe8);
  gridHelper.position.y = -3.01;
  scene.add(gridHelper);

  // Mouse controls for rotation
  renderer.domElement.addEventListener('mousedown', (e) => {
    mouseDown = true; lastMouseX = e.clientX; lastMouseY = e.clientY;
  });
  renderer.domElement.addEventListener('mousemove', (e) => {
    if (!mouseDown) return;
    rotY += (e.clientX - lastMouseX) * 0.005;
    rotX += (e.clientY - lastMouseY) * 0.005;
    rotX = Math.max(-1, Math.min(0.5, rotX));
    lastMouseX = e.clientX; lastMouseY = e.clientY;
  });
  renderer.domElement.addEventListener('mouseup', () => mouseDown = false);
  renderer.domElement.addEventListener('mouseleave', () => mouseDown = false);

  // Create initial molecules
  createMolecules('dry');

  threejsInited = true;
  renderThreeScene();

  window.addEventListener('resize', () => {
    const nw = container.clientWidth, nh = container.clientHeight;
    camera.aspect = nw / nh;
    camera.updateProjectionMatrix();
    renderer.setSize(nw, nh);
  });
}

function createMolecules(oxType) {
  molecules.forEach(m => waferGroup.remove(m));
  molecules = [];
  const color = oxType === 'dry' ? 0xff6347 : 0x4fc3f7;
  const count = 15;
  for (let i = 0; i < count; i++) {
    const geo = new THREE.SphereGeometry(0.08, 8, 8);
    const mat = new THREE.MeshPhongMaterial({
      color, emissive: color, emissiveIntensity: 0.3,
      transparent: true, opacity: 0.7
    });
    const sphere = new THREE.Mesh(geo, mat);
    sphere.position.set(
      (Math.random() - 0.5) * 7,
      2 + Math.random() * 3,
      (Math.random() - 0.5) * 4
    );
    sphere.userData = { speed: 0.005 + Math.random() * 0.01, startY: sphere.position.y };
    waferGroup.add(sphere);
    molecules.push(sphere);
  }
}

function updateThreeScene(thickness_um, colorHex, oxType) {
  if (!threejsInited) return;

  // Scale thickness for visibility (1 µm = 2 units in scene)
  const scaleH = Math.max(0.01, thickness_um * 2);
  const siConsumed = thickness_um * 0.44 * 2;

  // Update SiO2 geometry
  waferGroup.remove(sio2Mesh);
  const newGeo = new THREE.CylinderGeometry(4.5, 4.5, scaleH, 64);
  sio2Mesh.geometry.dispose();
  sio2Mesh.geometry = newGeo;
  sio2Mesh.position.y = -siConsumed + scaleH / 2;
  const c = hexToRgb(colorHex);
  sio2Mesh.material.color.setRGB(c.r / 255, c.g / 255, c.b / 255);
  waferGroup.add(sio2Mesh);

  // Adjust Si substrate to show consumption
  const siH = 3;
  siMesh.position.y = -siConsumed - siH / 2;
}

function animateMolecules(sio2TopY) {
  molecules.forEach(m => {
    m.position.y -= m.userData.speed;
    // When molecule reaches oxide top, slow down (diffusion)
    if (m.position.y < sio2TopY + 0.5) {
      m.position.y -= m.userData.speed * 0.3;
    }
    // Reset when below interface
    if (m.position.y < -1) {
      m.position.y = 3 + Math.random() * 2;
      m.position.x = (Math.random() - 0.5) * 7;
      m.position.z = (Math.random() - 0.5) * 4;
    }
  });
}

function renderThreeScene() {
  if (!threejsInited) return;
  threejsAnimId = requestAnimationFrame(renderThreeScene);

  // Auto-rotate slowly if not dragging
  if (!mouseDown) rotY += 0.002;

  const radius = 14;
  camera.position.x = radius * Math.sin(rotY) * Math.cos(rotX);
  camera.position.y = radius * Math.sin(-rotX) + 4;
  camera.position.z = radius * Math.cos(rotY) * Math.cos(rotX);
  camera.lookAt(0, 0, 0);

  const topY = sio2Mesh.position.y + (sio2Mesh.geometry.parameters ? sio2Mesh.geometry.parameters.height / 2 : 0);
  animateMolecules(topY);

  // Animate laser scanner
  if (laserMesh) {
    laserMesh.position.y = topY + 0.03;
    laserMesh.position.z += 0.06;
    if (laserMesh.position.z > 5.0) laserMesh.position.z = -5.0;
  }

  renderer.render(scene, camera);
}

// ═══════════════════════════════════════════════════════════════
// PART 5: TOP-DOWN WAFER VIEW (Canvas 2D)
// ═══════════════════════════════════════════════════════════════

function drawTopDownWafer(thickness_nm, orient, waferSize) {
  const canvas = document.getElementById('topDownCanvas');
  if (!canvas) return;
  const ctx = canvas.getContext('2d');
  const container = canvas.parentElement;
  canvas.width = container.clientWidth * 2;
  canvas.height = container.clientHeight * 2;
  ctx.scale(2, 2);
  const w = container.clientWidth, h = container.clientHeight;

  ctx.fillStyle = '#e2e8f0';
  ctx.fillRect(0, 0, w, h);

  const cx = w / 2, cy = h / 2;
  const radius = Math.min(w, h) * 0.38;
  const oxColor = getOxideColor(thickness_nm);

  // Wafer body with gradient
  const grad = ctx.createRadialGradient(cx - radius * 0.2, cy - radius * 0.2, 0, cx, cy, radius);
  grad.addColorStop(0, lightenColor(oxColor.hex, 20));
  grad.addColorStop(0.7, oxColor.hex);
  grad.addColorStop(1, darkenColor(oxColor.hex, 30));

  // Draw wafer with flat
  ctx.save();
  ctx.beginPath();
  const flatAngle = 0.15;
  ctx.arc(cx, cy, radius, flatAngle + Math.PI / 2, 2 * Math.PI + Math.PI / 2 - flatAngle);
  // Flat at bottom
  const flatY = cy + radius * Math.cos(flatAngle);
  const flatX1 = cx - radius * Math.sin(flatAngle);
  const flatX2 = cx + radius * Math.sin(flatAngle);
  ctx.lineTo(flatX2, flatY);
  ctx.closePath();
  ctx.fillStyle = grad;
  ctx.fill();

  // Edge bevel
  ctx.strokeStyle = 'rgba(0,0,0,0.08)';
  ctx.lineWidth = 2.5;
  ctx.stroke();
  ctx.restore();

  // Specular highlight
  ctx.save();
  ctx.globalAlpha = 0.20;
  ctx.beginPath();
  ctx.ellipse(cx - radius * 0.25, cy - radius * 0.25, radius * 0.5, radius * 0.3, -0.5, 0, Math.PI * 2);
  ctx.fillStyle = 'white';
  ctx.fill();
  ctx.restore();

  // Orientation notch label
  ctx.fillStyle = 'rgba(30,41,59,0.55)';
  ctx.font = '11px Inter, sans-serif';
  ctx.textAlign = 'center';
  ctx.fillText(`⟨${orient}⟩`, cx, flatY + 18);

  // Wafer size label
  ctx.fillStyle = 'rgba(30,41,59,0.35)';
  ctx.font = '10px JetBrains Mono, monospace';
  ctx.fillText(`${waferSize}mm wafer`, cx, cy + radius + 35);

  // Thickness label (centered on wafer with subtle bg)
  ctx.fillStyle = 'rgba(30,41,59,0.75)';
  ctx.font = 'bold 14px JetBrains Mono, monospace';
  ctx.fillText(`${thickness_nm.toFixed(1)} nm`, cx, cy - 5);
  ctx.fillStyle = 'rgba(30,41,59,0.45)';
  ctx.font = '11px Inter, sans-serif';
  ctx.fillText(oxColor.name, cx, cy + 14);
}

function lightenColor(hex, pct) {
  const c = hexToRgb(hex);
  return rgbToHex(c.r + (255 - c.r) * pct / 100, c.g + (255 - c.g) * pct / 100, c.b + (255 - c.b) * pct / 100);
}
function darkenColor(hex, pct) {
  const c = hexToRgb(hex);
  return rgbToHex(c.r * (100 - pct) / 100, c.g * (100 - pct) / 100, c.b * (100 - pct) / 100);
}

// ═══════════════════════════════════════════════════════════════
// PART 6: CHART.JS MANAGEMENT
// ═══════════════════════════════════════════════════════════════

let thicknessChartInst = null, rateChartInst = null, compareChartInst = null, compareRateChartInst = null;

const CHART_COLORS = {
  primary: '#6366f1',
  secondary: '#0891b2',
  tertiary: '#d97706',
  fill1: 'rgba(99,102,241,0.10)',
  fill2: 'rgba(8,145,178,0.10)',
  grid: 'rgba(99,102,241,0.06)',
  text: '#475569',
  muted: '#94a3b8'
};

function chartDefaults() {
  return {
    responsive: true, maintainAspectRatio: false,
    interaction: { mode: 'nearest', axis: 'x', intersect: false },
    plugins: {
      legend: {
        display: true, position: 'top',
        labels: { color: CHART_COLORS.text, font: { family: "'Inter'", size: 11, weight: '500' }, usePointStyle: true, pointStyle: 'circle', padding: 14 }
      },
      tooltip: {
        backgroundColor: 'rgba(30,41,59,0.92)', titleColor: '#f1f5f9', bodyColor: '#cbd5e1',
        borderColor: 'rgba(99,102,241,0.25)', borderWidth: 1, cornerRadius: 8, padding: 12,
        titleFont: { family: "'Inter'", weight: '600' },
        bodyFont: { family: "'JetBrains Mono'", size: 11 }
      }
    },
    scales: {
      x: {
        type: 'linear',
        title: { display: true, text: 'Time (hr)', color: CHART_COLORS.text, font: { family: "'Inter'", size: 12, weight: '600' } },
        ticks: { color: CHART_COLORS.muted, font: { family: "'JetBrains Mono'", size: 10 } },
        grid: { color: CHART_COLORS.grid }
      },
      y: {
        title: { display: true, color: CHART_COLORS.text, font: { family: "'Inter'", size: 12, weight: '600' } },
        ticks: { color: CHART_COLORS.muted, font: { family: "'JetBrains Mono'", size: 10 } },
        grid: { color: CHART_COLORS.grid }, beginAtZero: true
      }
    },
    animation: { duration: 700, easing: 'easeOutQuart' }
  };
}

function bestUnit(thicknesses_um) {
  const mx = Math.max(...thicknesses_um);
  if (mx >= 1) return { factor: 1, label: 'µm', unit: 'µm' };
  if (mx >= 0.01) return { factor: 1000, label: 'nm', unit: 'nm' };
  return { factor: 10000, label: 'Å', unit: 'Å' };
}

function createThicknessChart(times, thicknesses_um, label, stageBreaks) {
  const canvas = document.getElementById('thicknessChart');
  const ctx = canvas.getContext('2d');
  if (thicknessChartInst) thicknessChartInst.destroy();

  const u = bestUnit(thicknesses_um);
  const data = times.map((t, i) => ({ x: t, y: thicknesses_um[i] * u.factor }));

  const gradient = ctx.createLinearGradient(0, 0, 0, 280);
  gradient.addColorStop(0, CHART_COLORS.fill1);
  gradient.addColorStop(1, 'rgba(129,140,248,0.01)');

  const opts = chartDefaults();
  opts.scales.y.title.text = `Oxide Thickness (${u.label})`;

  thicknessChartInst = new Chart(ctx, {
    type: 'line',
    data: {
      datasets: [{
        label, data, borderColor: CHART_COLORS.primary,
        backgroundColor: gradient, borderWidth: 2.5, fill: true,
        tension: 0.35, pointRadius: 0, pointHoverRadius: 5,
        pointHoverBackgroundColor: CHART_COLORS.primary,
        pointHoverBorderColor: '#fff', pointHoverBorderWidth: 2
      }]
    },
    options: opts
  });
}

function createRateChart(times, rates_um_hr, label) {
  const canvas = document.getElementById('rateChart');
  const ctx = canvas.getContext('2d');
  if (rateChartInst) rateChartInst.destroy();

  const data = times.map((t, i) => ({ x: t, y: rates_um_hr[i] }));

  const opts = chartDefaults();
  opts.scales.y.title.text = 'Growth Rate (µm/hr)';

  rateChartInst = new Chart(ctx, {
    type: 'line',
    data: {
      datasets: [{
        label, data, borderColor: CHART_COLORS.secondary,
        backgroundColor: CHART_COLORS.fill2, borderWidth: 2, fill: true,
        tension: 0.35, pointRadius: 0, pointHoverRadius: 5,
        pointHoverBackgroundColor: CHART_COLORS.secondary
      }]
    },
    options: opts
  });
}

function createComparisonChart(times, dgThicknesses, massoudThicknesses, dgRates, massoudRates, label, zoomed = false) {
  // 1. Thickness Comparison Chart — with shaded difference area
  const canvasT = document.getElementById('compareChart');
  const ctxT = canvasT.getContext('2d');
  if (compareChartInst) compareChartInst.destroy();

  const u = bestUnit([...dgThicknesses, ...massoudThicknesses]);
  const dgDataT = times.map((t, i) => ({ x: t, y: dgThicknesses[i] * u.factor }));
  const mDataT = times.map((t, i) => ({ x: t, y: massoudThicknesses[i] * u.factor }));

  // Compute percentage difference at final point
  const dgFinal = dgThicknesses[dgThicknesses.length - 1];
  const mFinal = massoudThicknesses[massoudThicknesses.length - 1];
  const pctDiff = dgFinal > 0 ? (((mFinal - dgFinal) / dgFinal) * 100).toFixed(1) : '0';

  const optsT = chartDefaults();
  optsT.scales.y.title.text = `Oxide Thickness (${u.label})`;
  const titleT = `Thickness Comparison  |  Massoud is ${pctDiff}% thicker${zoomed ? ' (Zoomed to < 50nm)' : ''}`;
  optsT.plugins.title = { display: true, text: titleT, color: CHART_COLORS.text, font: { size: 13, weight: '600' } };
  optsT.plugins.tooltip.callbacks = {
    afterBody: function(items) {
      if (!items.length) return '';
      const idx = items[0].dataIndex;
      const dgVal = dgThicknesses[idx] * u.factor;
      const mVal = massoudThicknesses[idx] * u.factor;
      const diff = mVal - dgVal;
      const pct = dgVal > 0 ? ((diff / dgVal) * 100).toFixed(1) : '0';
      return `Δ = ${diff.toFixed(2)} ${u.label} (${pct}%)`;
    }
  };

  compareChartInst = new Chart(ctxT, {
    type: 'line',
    data: {
      datasets: [
        {
          label: 'Deal-Grove', data: dgDataT, borderColor: '#4f46e5',
          borderWidth: 2.5, fill: false, tension: 0.3, pointRadius: 0, borderDash: [8, 4],
          pointHoverRadius: 6, pointHoverBackgroundColor: '#4f46e5'
        },
        {
          label: 'Massoud (Enhanced)', data: mDataT, borderColor: '#ea580c',
          backgroundColor: 'rgba(234,88,12,0.12)',
          borderWidth: 3, fill: '-1', tension: 0.3, pointRadius: 0,
          pointHoverRadius: 6, pointHoverBackgroundColor: '#ea580c'
        }
      ]
    },
    options: optsT
  });

  // 2. Rate Comparison Chart — with shaded difference area
  const canvasR = document.getElementById('compareRateChart');
  const ctxR = canvasR.getContext('2d');
  if (compareRateChartInst) compareRateChartInst.destroy();

  const dgDataR = times.map((t, i) => ({ x: t, y: dgRates[i] }));
  const mDataR = times.map((t, i) => ({ x: t, y: massoudRates[i] }));

  // Compute max rate difference
  let maxRateDiff = 0;
  for (let i = 0; i < dgRates.length; i++) {
    const diff = massoudRates[i] - dgRates[i];
    if (diff > maxRateDiff) maxRateDiff = diff;
  }
  const ratePctStr = dgRates[0] > 0 ? ((maxRateDiff / dgRates[0]) * 100).toFixed(0) : '0';

  const optsR = chartDefaults();
  optsR.scales.y.title.text = 'Growth Rate (µm/hr)';
  const titleR = `Growth Rate Comparison  |  Peak enhancement: ${ratePctStr}%${zoomed ? ' (Zoomed to < 50nm)' : ''}`;
  optsR.plugins.title = { display: true, text: titleR, color: CHART_COLORS.text, font: { size: 13, weight: '600' } };

  compareRateChartInst = new Chart(ctxR, {
    type: 'line',
    data: {
      datasets: [
        {
          label: 'Deal-Grove Rate', data: dgDataR, borderColor: '#4f46e5',
          borderWidth: 2.5, fill: false, tension: 0.3, pointRadius: 0, borderDash: [8, 4],
          pointHoverRadius: 6, pointHoverBackgroundColor: '#4f46e5'
        },
        {
          label: 'Massoud Rate (Enhanced)', data: mDataR, borderColor: '#ea580c',
          backgroundColor: 'rgba(234,88,12,0.15)',
          borderWidth: 3, fill: '-1', tension: 0.3, pointRadius: 0,
          pointHoverRadius: 6, pointHoverBackgroundColor: '#ea580c'
        }
      ]
    },
    options: optsR
  });
}

// ═══════════════════════════════════════════════════════════════
// PART 7: UI MANAGEMENT & APP STATE
// ═══════════════════════════════════════════════════════════════

const state = {
  model: 'dealgrove',
  mode: 'single',
  orient: '100',
  waferSize: 200,
  tempC: 1000,
  oxType: 'dry',
  pressure: 1.0,
  time: 5.0,
  computeMode: 'time',
  targetThicknessNm: 150,
  initOxide: 0,
  unit: 'nm',
  stages: [],
  animPlaying: false,
  animProgress: 0,
  animSpeed: 1,
  lastResult: null
};

let animFrameId = null;

function initUI() {
  // Toggle groups
  setupToggle('.model-btn', (val) => { state.model = val; updateMassoudWarning(); }, 'model');
  setupToggle('.mode-btn', (val) => {
    state.mode = val;
    document.getElementById('singleStageParams').classList.toggle('hidden', val === 'multi');
    document.getElementById('multiStageBuilder').classList.toggle('hidden', val === 'single');
    document.getElementById('multiStageResults').classList.toggle('hidden', val === 'single');
  }, 'mode');
  setupToggle('.compute-btn', (val) => { 
    state.computeMode = val; 
    document.getElementById('timeInputGroup').classList.toggle('hidden', val === 'thickness');
    document.getElementById('targetThickGroup').classList.toggle('hidden', val === 'time');
    runSimulation();
  }, 'compute');
  setupToggle('.orient-btn', (val) => { state.orient = val; }, 'orient');
  setupToggle('.ox-btn', (val) => {
    state.oxType = val;
    if (threejsInited) createMolecules(val);
    updateMassoudWarning();
  }, 'ox');
  setupToggle('.unit-btn', (val) => { state.unit = val; updateDisplayUnit(); }, 'unit');

  // Sliders
  bindSlider('tempSlider', 'tempInput', (v) => { state.tempC = parseInt(v); });
  bindSlider('pressSlider', 'pressInput', (v) => { state.pressure = parseFloat(v); });
  bindSlider('timeSlider', 'timeInput', (v) => { state.time = parseFloat(v); });
  bindSlider('targetThickSlider', 'targetThickInput', (v) => { state.targetThicknessNm = parseFloat(v); });

  // Number inputs
  document.getElementById('initOxide').addEventListener('change', (e) => {
    state.initOxide = parseFloat(e.target.value) || 0;
  });
  const mio = document.getElementById('multiInitOxide');
  if (mio) mio.addEventListener('change', (e) => {
    state.initOxide = parseFloat(e.target.value) || 0;
  });

  // Selects
  document.getElementById('waferSize').addEventListener('change', (e) => {
    state.waferSize = parseInt(e.target.value);
  });

  // Run button
  document.getElementById('btnRun').addEventListener('click', runSimulation);

  // Multi-stage
  document.getElementById('btnAddStage').addEventListener('click', addStage);

  // Viz tabs
  document.querySelectorAll('.viz-tabs .tab-btn').forEach(btn => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('.viz-tabs .tab-btn').forEach(b => b.classList.remove('active'));
      btn.classList.add('active');
      const viz = btn.dataset.viz;
      document.getElementById('crossSectionContainer').classList.toggle('hidden', viz !== 'cross');
      document.getElementById('topDownContainer').classList.toggle('hidden', viz !== 'top');
      // Redraw top-down view when tab is shown (canvas may have had 0 size when hidden)
      if (viz === 'top' && state.lastResult) {
        setTimeout(() => {
          drawTopDownWafer(state.lastResult.finalThickness_nm, state.orient, state.waferSize);
        }, 50);
      }
    });
  });

  // Chart tabs
  document.querySelectorAll('.chart-tabs .tab-btn').forEach(btn => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('.chart-tabs .tab-btn').forEach(b => b.classList.remove('active'));
      btn.classList.add('active');
      document.querySelectorAll('.chart-wrapper').forEach(w => w.classList.remove('active'));
      const chart = btn.dataset.chart;
      const wrapId = { thickness: 'thicknessChartWrap', rate: 'rateChartWrap', compare: 'compareChartWrap' };
      document.getElementById(wrapId[chart]).classList.add('active');
    });
  });

  // Collapsibles
  document.getElementById('arrheniusToggle').addEventListener('click', function () {
    const sec = document.getElementById('arrheniusSection');
    sec.classList.toggle('collapsed');
    this.textContent = sec.classList.contains('collapsed') ? 'Arrhenius Parameters ▸' : 'Arrhenius Parameters ▾';
  });
  document.getElementById('explanationToggle').addEventListener('click', function () {
    const sec = document.getElementById('explanationSection');
    sec.classList.toggle('collapsed');
    this.textContent = sec.classList.contains('collapsed') ? "What's Happening? ▸" : "What's Happening? ▾";
  });

  // Animation controls
  document.getElementById('btnPlayPause').addEventListener('click', toggleAnimation);
  document.getElementById('animSpeed').addEventListener('change', (e) => {
    state.animSpeed = parseFloat(e.target.value);
  });

  // Build color strip
  buildColorStrip();

  // Initialize 3D scene
  initThreeScene();

  // Add initial multi-stage entries
  addStage(); addStage();

  // Run initial simulation
  runSimulation();
}

function setupToggle(selector, callback, attr) {
  document.querySelectorAll(selector).forEach(btn => {
    btn.addEventListener('click', () => {
      document.querySelectorAll(selector).forEach(b => b.classList.remove('active'));
      btn.classList.add('active');
      callback(btn.dataset[attr]);
    });
  });
}

function bindSlider(sliderId, inputId, callback) {
  const slider = document.getElementById(sliderId);
  const input = document.getElementById(inputId);
  
  // When slider moves, update input and state
  slider.addEventListener('input', () => {
    input.value = slider.value;
    callback(slider.value);
  });
  
  // When input is manually entered, update slider and state
  input.addEventListener('input', () => {
    let val = parseFloat(input.value);
    if (!isNaN(val)) {
      slider.value = val;
      callback(val);
      runSimulation(); // auto-run on manual typings
    }
  });
}

function updateMassoudWarning() {
  // Massoud only valid for dry oxidation
  if (state.model === 'massoud' && state.oxType === 'wet') {
    state.model = 'dealgrove';
    document.querySelectorAll('.model-btn').forEach(b => b.classList.remove('active'));
    document.getElementById('modelDG').classList.add('active');
  }
}

// ═══════════════════════════════════════════════════════════════
// PART 8: MULTI-STAGE BUILDER
// ═══════════════════════════════════════════════════════════════

let stageIdCounter = 0;

function addStage() {
  const id = stageIdCounter++;
  const stageData = { id, temp: 1000, oxType: 'dry', duration: 2 };
  state.stages.push(stageData);
  renderStages();
}

function removeStage(id) {
  state.stages = state.stages.filter(s => s.id !== id);
  renderStages();
}

function renderStages() {
  const container = document.getElementById('stageList');
  container.innerHTML = '';
  state.stages.forEach((s, idx) => {
    const div = document.createElement('div');
    div.className = 'stage-card';
    div.innerHTML = `
      <div class="stage-header">
        <span class="stage-num">Stage ${idx + 1}</span>
        <button class="btn-remove" data-id="${s.id}" title="Remove">✕</button>
      </div>
      <div class="stage-row">
        <div>
          <label>Temp (°C)</label>
          <input type="number" value="${s.temp}" min="700" max="1200" step="10" data-id="${s.id}" data-field="temp">
        </div>
        <div>
          <label>Duration (hr)</label>
          <input type="number" value="${s.duration}" min="0.1" max="100" step="0.1" data-id="${s.id}" data-field="duration">
        </div>
      </div>
      <div class="stage-row">
        <div>
          <label>Type</label>
          <select data-id="${s.id}" data-field="oxType">
            <option value="dry" ${s.oxType === 'dry' ? 'selected' : ''}>Dry O₂</option>
            <option value="wet" ${s.oxType === 'wet' ? 'selected' : ''}>Wet H₂O</option>
          </select>
        </div>
        <div></div>
      </div>
    `;
    container.appendChild(div);
    if (idx < state.stages.length - 1) {
      const conn = document.createElement('div');
      conn.className = 'stage-connector';
      conn.textContent = '↓';
      container.appendChild(conn);
    }

    // Event listeners
    div.querySelector('.btn-remove').addEventListener('click', () => removeStage(s.id));
    div.querySelectorAll('input, select').forEach(inp => {
      inp.addEventListener('change', (e) => {
        const field = e.target.dataset.field;
        const sid = parseInt(e.target.dataset.id);
        const stage = state.stages.find(x => x.id === sid);
        if (stage) {
          if (field === 'temp' || field === 'duration') stage[field] = parseFloat(e.target.value);
          else stage[field] = e.target.value;
        }
      });
    });
  });
}

// ═══════════════════════════════════════════════════════════════
// PART 9: SIMULATION RUNNER
// ═══════════════════════════════════════════════════════════════

function runSimulation() {
  let times, thicknesses, rates, dgParams, finalThickness_um;
  let stageResults = null;

  if (state.mode === 'single') {
    // INVERSE SOLVER LOGIC
    if (state.computeMode === 'thickness') {
      const targetUm = state.targetThicknessNm / 1000;
      if (targetUm <= state.initOxide) {
        state.time = 0;
      } else if (state.model === 'massoud' && state.oxType === 'dry') {
        const T = state.tempC + 273.15;
        const p = DEAL_GROVE.dry;
        const B = arrhenius(p.B0, p.Ea_B, T) * state.pressure;
        const BA = arrhenius(p.BA0[state.orient], p.Ea_BA, T) * state.pressure;
        const A = B / BA;
        const C1 = arrhenius(MASSOUD.C1_0, MASSOUD.Ea_C1, T);
        const C2 = arrhenius(MASSOUD.C2_0, MASSOUD.Ea_C2, T);
        const L1 = MASSOUD.L1, L2 = MASSOUD.L2;
        let t = 0, x = state.initOxide > 0 ? state.initOxide : p.xi_default;
        const dt = 0.005; 
        while(x < targetUm && t < 1000) {
          t += dt;
          x += (B / (A + 2 * x) + C1 * Math.exp(-x / L1) + C2 * Math.exp(-x / L2)) * dt;
        }
        state.time = t;
      } else {
        const dg = calcDealGroveParams(state.tempC, state.oxType, state.orient, state.initOxide, state.pressure);
        state.time = Math.max(0, (targetUm * targetUm + dg.A * targetUm) / dg.B - dg.tau);
      }
      
      // Update UI for the solved time without triggering recurse
      const timeSlider = document.getElementById('timeSlider');
      const timeInput = document.getElementById('timeInput');
      timeSlider.value = state.time;
      timeInput.value = state.time.toFixed(2);
    }
  
    if (state.model === 'massoud' && state.oxType === 'dry') {
      const res = massoudRK4(state.tempC, state.orient, state.initOxide, state.pressure, state.time, 300);
      times = res.times; thicknesses = res.thicknesses; rates = res.rates;
      dgParams = {
        B: res.B, BA: res.BA, A: res.A, T: res.T, tau: 0,
        B0: res.B0, Ea_B: res.Ea_B, BA0: res.BA0, Ea_BA: res.Ea_BA
      };
      finalThickness_um = thicknesses[thicknesses.length - 1];

      // Compute Deal-Grove for comparison — use near-zero initial to show full Massoud enhancement
      const compInitOxide = 0.001; // 1 nm starting point to capture enhancement
      const dgP = calcDealGroveParams(state.tempC, 'dry', state.orient, compInitOxide, state.pressure);
      
      // Zoom X-axis to the "enhancement regime" (first ~50nm) to make it highly visible
      const targetUm = 0.05; 
      const t_50nm = Math.max(0.01, (targetUm * targetUm + dgP.A * targetUm) / dgP.B - dgP.tau);
      
      let compMaxTime = state.time;
      let zoomed = false;
      if (state.time > t_50nm * 1.5) {
        compMaxTime = t_50nm * 1.5;
        zoomed = true;
      }
      if (state.time <= 0) compMaxTime = 0.1;

      const dgCurve = generateDealGroveCurve(dgP, compMaxTime, 500);
      const mComp = massoudRK4(state.tempC, state.orient, compInitOxide, state.pressure, compMaxTime, 500);
      createComparisonChart(dgCurve.times, dgCurve.thicknesses, mComp.thicknesses, dgCurve.rates, mComp.rates,
        `${state.tempC}°C, Dry, ⟨${state.orient}⟩`, zoomed);
    } else {
      dgParams = calcDealGroveParams(state.tempC, state.oxType, state.orient, state.initOxide, state.pressure);
      const curve = generateDealGroveCurve(dgParams, state.time, 300);
      times = curve.times; thicknesses = curve.thicknesses; rates = curve.rates;
      finalThickness_um = thicknesses[thicknesses.length - 1];

      // For comparison, if dry, compute Massoud from near-zero to show full enhancement
      if (state.oxType === 'dry') {
        const compInitOxide = 0.001;
        const dgComp = calcDealGroveParams(state.tempC, 'dry', state.orient, compInitOxide, state.pressure);
        
        // Zoom X-axis to the "enhancement regime" (first ~50nm) to make it highly visible
        const targetUm = 0.05; 
        const t_50nm = Math.max(0.01, (targetUm * targetUm + dgComp.A * targetUm) / dgComp.B - dgComp.tau);
        
        let compMaxTime = state.time;
        let zoomed = false;
        if (state.time > t_50nm * 1.5) {
          compMaxTime = t_50nm * 1.5;
          zoomed = true;
        }
        if (state.time <= 0) compMaxTime = 0.1;

        const dgCurveComp = generateDealGroveCurve(dgComp, compMaxTime, 500);
        const mComp = massoudRK4(state.tempC, state.orient, compInitOxide, state.pressure, compMaxTime, 500);
        createComparisonChart(dgCurveComp.times, dgCurveComp.thicknesses, mComp.thicknesses, dgCurveComp.rates, mComp.rates,
          `${state.tempC}°C, Dry, ⟨${state.orient}⟩`, zoomed);
      } else {
        // In wet oxidation, Massoud isn't typically used — show a note
        createComparisonChart(times, thicknesses, thicknesses, rates, rates,
          `${state.tempC}°C, Wet, ⟨${state.orient}⟩`);
      }
    }
  } else {
    // Multi-stage
    const res = generateMultiStageCurve(state.stages, state.initOxide, state.model, state.orient, state.pressure);
    times = res.times; thicknesses = res.thicknesses; rates = res.rates;
    stageResults = res.stageResults;
    finalThickness_um = thicknesses[thicknesses.length - 1];

    // Use last stage's params for display
    if (stageResults.length > 0) {
      const last = stageResults[stageResults.length - 1];
      dgParams = {
        B: last.params.B, BA: last.params.BA, A: last.params.A,
        T: last.params.T, tau: 0,
        B0: DEAL_GROVE[last.oxType].B0, Ea_B: DEAL_GROVE[last.oxType].Ea_B,
        BA0: DEAL_GROVE[last.oxType].BA0[state.orient],
        Ea_BA: DEAL_GROVE[last.oxType].Ea_BA
      };
    } else {
      dgParams = calcDealGroveParams(1000, 'dry', '100', 0, 1);
    }

    // Comparison chart disabled for multi-stage
    if (compareChartInst) compareChartInst.destroy();
  }

  const finalThickness_nm = finalThickness_um * 1000;
  const oxColor = getOxideColor(finalThickness_nm);
  const regime = getGrowthRegime(finalThickness_um, dgParams.A);

  // Store result
  state.lastResult = { times, thicknesses, rates, dgParams, finalThickness_um, finalThickness_nm, oxColor, regime, stageResults };

  // Update charts
  const chartLabel = state.mode === 'single'
    ? `${state.model === 'massoud' ? 'Massoud' : 'Deal-Grove'}: ${state.tempC}°C, ${state.oxType === 'dry' ? 'Dry' : 'Wet'}, ⟨${state.orient}⟩`
    : `Multi-Stage (${state.stages.length} stages)`;
  createThicknessChart(times, thicknesses, chartLabel);
  createRateChart(times, rates, 'Growth Rate');

  // Update 3D
  updateThreeScene(finalThickness_um, oxColor.hex, state.oxType);
  drawTopDownWafer(finalThickness_nm, state.orient, state.waferSize);

  // Update UI
  updateResults(dgParams, finalThickness_um, oxColor, regime, stageResults);
  updateExplanation(finalThickness_um, regime, dgParams);
  updateVizInfo(finalThickness_nm, state.time, regime, oxColor);

  // Animate results
  document.querySelectorAll('.result-card').forEach((el, i) => {
    el.style.animation = 'none';
    el.offsetHeight;
    el.style.animation = `fadeInUp 0.4s ease ${i * 0.06}s both`;
  });
}

function updateResults(dgP, finalUm, oxColor, regime, stageResults) {
  // Primary result
  updateDisplayUnit();

  // Color swatch
  document.getElementById('colorSwatch').style.background = oxColor.hex;
  document.getElementById('colorSwatch').style.boxShadow = `0 0 20px ${oxColor.hex}40`;
  document.getElementById('colorName').textContent = oxColor.name;

  // Regime
  const ri = document.getElementById('regimeIndicator');
  const rt = document.getElementById('regimeText');
  rt.textContent = regime.label;
  const regColors = { linear: '#10b981', parabolic: '#f59e0b', transition: '#06b6d4' };
  ri.style.borderColor = `${regColors[regime.regime]}30`;
  ri.style.background = `${regColors[regime.regime]}10`;
  rt.style.color = regColors[regime.regime];
  ri.querySelector('.regime-dot').style.background = regColors[regime.regime];

  // Rate constants
  document.getElementById('resB').textContent = dgP.B.toExponential(4);
  document.getElementById('resBA').textContent = dgP.BA.toExponential(4);
  document.getElementById('resA').textContent = dgP.A.toExponential(4);
  document.getElementById('resTau').textContent = (dgP.tau || 0).toExponential(4);

  // Arrhenius
  document.getElementById('arrB0').textContent = (dgP.B0 || 0).toExponential(2);
  document.getElementById('arrEaB').textContent = (dgP.Ea_B || 0).toFixed(2);
  document.getElementById('arrBA0').textContent = (dgP.BA0 || 0).toExponential(2);
  document.getElementById('arrEaBA').textContent = (dgP.Ea_BA || 0).toFixed(2);
  document.getElementById('arrTempK').textContent = (dgP.T || 0).toFixed(2);
  document.getElementById('arrPress').textContent = state.pressure.toFixed(1);

  // Multi-stage results
  const msDiv = document.getElementById('multiStageResults');
  const msListDiv = document.getElementById('stageResultsList');
  if (stageResults && stageResults.length > 0) {
    msDiv.classList.remove('hidden');
    msListDiv.innerHTML = '';
    stageResults.forEach(sr => {
      const item = document.createElement('div');
      item.className = 'stage-result-item';
      item.innerHTML = `
        <span class="sri-label">Stage ${sr.stage} (${sr.temp}°C, ${sr.oxType === 'dry' ? 'Dry' : 'Wet'}, ${sr.duration}h)</span>
        <span class="sri-value">${(sr.startThickness * 1000).toFixed(1)} → ${(sr.endThickness * 1000).toFixed(1)} nm</span>
      `;
      msListDiv.appendChild(item);
    });
  } else {
    msDiv.classList.add('hidden');
  }
}

function updateDisplayUnit() {
  if (!state.lastResult) return;
  const um = state.lastResult.finalThickness_um;
  let displayVal, unitLabel;
  if (state.unit === 'A') { displayVal = (um * 10000).toFixed(1); unitLabel = 'Å'; }
  else if (state.unit === 'nm') { displayVal = (um * 1000).toFixed(2); unitLabel = 'nm'; }
  else { displayVal = um.toFixed(4); unitLabel = 'µm'; }

  document.getElementById('resThickness').textContent = displayVal;
  document.getElementById('resUnitLabel').textContent = unitLabel;
}

function updateVizInfo(thickness_nm, time, regime, oxColor) {
  document.getElementById('vizThickness').textContent = `Thickness: ${thickness_nm.toFixed(1)} nm`;
  document.getElementById('vizTime').textContent = `Time: ${time.toFixed(2)} hr`;
  document.getElementById('vizRegime').textContent = `Regime: ${regime.regime}`;
  document.getElementById('vizColor').textContent = `Color: ${oxColor.name}`;
}

function updateExplanation(finalUm, regime, dgP) {
  const nm = finalUm * 1000;
  const siConsumed_nm = nm * 0.44;
  const oxType = state.oxType === 'dry' ? 'dry O₂' : 'wet H₂O (steam)';
  const modelName = state.model === 'massoud' ? 'Massoud (enhanced thin-oxide)' : 'Deal-Grove (linear-parabolic)';

  let text = `📐 Using the ${modelName} model at ${state.tempC}°C with ${oxType} oxidation on ⟨${state.orient}⟩ silicon.\n\n`;
  text += `🔬 The oxide grew to ${nm.toFixed(1)} nm (${finalUm.toFixed(4)} µm) in ${state.time.toFixed(1)} hours.\n\n`;
  text += `⚡ Silicon consumed: ${siConsumed_nm.toFixed(1)} nm into the substrate (44% of oxide thickness).\n`;
  text += `📏 Oxide above original surface: ${(nm - siConsumed_nm).toFixed(1)} nm.\n\n`;

  if (regime.regime === 'linear') {
    text += `📊 The growth is in the LINEAR regime — the oxide is thin relative to A (${(dgP.A * 1000).toFixed(1)} nm). `;
    text += `Growth is limited by the surface reaction rate (B/A = ${dgP.BA.toExponential(3)} µm/hr). `;
    text += `The oxidant can easily diffuse through the thin oxide to react at the Si/SiO₂ interface.`;
  } else if (regime.regime === 'parabolic') {
    text += `📊 The growth is in the PARABOLIC regime — the oxide is thick relative to A. `;
    text += `Growth is limited by diffusion of the oxidant through the existing oxide (B = ${dgP.B.toExponential(3)} µm²/hr). `;
    text += `The thicker the oxide, the slower the growth — hence the √t dependence.`;
  } else {
    text += `📊 The growth is in the TRANSITION regime — between linear and parabolic behavior. `;
    text += `Both reaction rate and diffusion contribute to limiting the growth.`;
  }

  if (state.model === 'massoud') {
    text += `\n\n🔍 Massoud enhancement: Two exponential terms (C₁e^(-x/L₁) + C₂e^(-x/L₂)) boost the rate for x < 30 nm. `;
    text += `L₁ ≈ 1 nm affects the first ~5 nm; L₂ ≈ 7 nm affects up to ~25 nm.`;
  }

  document.getElementById('explanationText').textContent = text;
}

// ═══════════════════════════════════════════════════════════════
// PART 10: ANIMATION SYSTEM
// ═══════════════════════════════════════════════════════════════

function toggleAnimation() {
  state.animPlaying = !state.animPlaying;
  document.getElementById('btnPlayPause').textContent = state.animPlaying ? '⏸' : '▶';
  if (state.animPlaying) {
    state.animProgress = 0;
    startAnimation();
  } else {
    if (animFrameId) cancelAnimationFrame(animFrameId);
  }
}

function startAnimation() {
  if (!state.lastResult || !state.animPlaying) return;
  const { times, thicknesses } = state.lastResult;
  const totalFrames = times.length;

  function step() {
    if (!state.animPlaying) return;
    const idx = Math.min(Math.floor(state.animProgress), totalFrames - 1);
    const t = times[idx];
    const x_um = thicknesses[idx];
    const x_nm = x_um * 1000;
    const color = getOxideColor(x_nm);
    const regime = getGrowthRegime(x_um, state.lastResult.dgParams.A);

    updateThreeScene(x_um, color.hex, state.oxType);
    drawTopDownWafer(x_nm, state.orient, state.waferSize);

    document.getElementById('vizThickness').textContent = `Thickness: ${x_nm.toFixed(1)} nm`;
    document.getElementById('vizTime').textContent = `Time: ${t.toFixed(2)} hr`;
    document.getElementById('vizRegime').textContent = `Regime: ${regime.regime}`;
    document.getElementById('vizColor').textContent = `Color: ${color.name}`;

    state.animProgress += state.animSpeed * 1.5;

    if (state.animProgress >= totalFrames) {
      state.animPlaying = false;
      document.getElementById('btnPlayPause').textContent = '▶';
      // Show final state
      runSimulation();
      return;
    }
    animFrameId = requestAnimationFrame(step);
  }
  step();
}

// ═══════════════════════════════════════════════════════════════
// PART 11: COLOR STRIP & EDUCATION
// ═══════════════════════════════════════════════════════════════

function buildColorStrip() {
  const strip = document.getElementById('colorStrip');
  strip.innerHTML = '';
  OXIDE_COLORS.forEach(c => {
    const item = document.createElement('div');
    item.className = 'color-strip-item';
    item.style.background = c.hex;
    item.innerHTML = `<div class="color-strip-tooltip">${c.nm} nm – ${c.name}</div>`;
    strip.appendChild(item);
  });
}

// ═══════════════════════════════════════════════════════════════
// PART 12: OXYBOT – AI TEACHING ASSISTANT (Free Keyless API)
// ═══════════════════════════════════════════════════════════════

const FREE_AI_URL = 'https://text.pollinations.ai/openai';

const OXYBOT_SYSTEM_PROMPT = `You are OxyBot, the built-in AI teaching assistant for OxySim – an Advanced Silicon Oxidation Simulator created for an IC Fabrication university course.

Your expertise spans:
• Silicon thermal oxidation (wet & dry O₂)
• The Deal-Grove linear-parabolic model (1965) and its derivation
• The Massoud thin-oxide enhancement model (1985)
• Arrhenius temperature dependence of rate constants (B, B/A)
• Crystal orientation effects (⟨100⟩, ⟨111⟩, ⟨110⟩)
• Thin-film interference colors of SiO₂
• Silicon consumption (44% rule), LOCOS, gate oxide growth
• Multi-stage oxidation processes in IC fabrication
• General semiconductor fabrication concepts (diffusion, ion implantation, CVD, etching, lithography, etc.)

Rules:
1. Keep answers concise, clear, and suitable for an undergraduate engineering student.
2. Use equations when helpful. Format math neatly with symbols (e.g., x₀² + A·x₀ = B·(t + τ)).
3. If the user asks something completely unrelated to semiconductors, engineering, or science, politely tell them you specialize in IC Fabrication and silicon oxidation topics.
4. Use bullet points and bold text for key terms to make answers scannable.
5. When discussing Deal-Grove, always reference the linear (reaction-limited) and parabolic (diffusion-limited) regimes.
6. Be encouraging and educational – you are a tutor, not just a search engine.
7. Use markdown formatting: **bold**, *italic*, \`code\`, bullet points, numbered lists.`;

let oxybotHistory = [];
let oxybotOpen = false;

function initOxyBot() {
  const toggle = document.getElementById('oxybot-toggle');
  const container = document.getElementById('oxybot-container');
  const closeBtn = document.getElementById('oxybot-close');
  const sendBtn = document.getElementById('oxybot-send');
  const input = document.getElementById('oxybot-input');

  if (!toggle || !container) return;

  toggle.addEventListener('click', () => {
    oxybotOpen = !oxybotOpen;
    container.classList.toggle('hidden', !oxybotOpen);
    if (oxybotOpen) {
      input.focus();
    }
  });

  closeBtn.addEventListener('click', () => {
    oxybotOpen = false;
    container.classList.add('hidden');
  });

  sendBtn.addEventListener('click', () => sendOxyBotMessage());
  input.addEventListener('keydown', (e) => {
    if (e.key === 'Enter' && !e.shiftKey) {
      e.preventDefault();
      sendOxyBotMessage();
    }
  });
}

function sendOxyBotMessage() {
  const input = document.getElementById('oxybot-input');
  const text = input.value.trim();
  if (!text) return;

  // Add user message to UI
  appendChatMessage('user', text);
  input.value = '';
  input.focus();

  // Add to conversation history
  oxybotHistory.push({ role: 'user', content: text });

  // Show typing indicator
  const typing = showTypingIndicator();

  // Call Free Keyless API
  callFreeAPI()
    .then(response => {
      removeTypingIndicator(typing);
      appendChatMessage('bot', response);
      oxybotHistory.push({ role: 'assistant', content: response });
    })
    .catch(err => {
      removeTypingIndicator(typing);
      const errorMsg = `⚠️ **Connection Error:** I couldn't reach the Free AI servers. \n\nDetails: ${err.message}`;
      appendChatMessage('bot', errorMsg);
    });
}

async function callFreeAPI() {
  const stateContext = `
[CURRENT SIMULATION STATE]
Temperature: ${state.tempC}°C
Pressure: ${state.pressure} atm
Time: ${state.time} hrs
Oxidation Type: ${state.oxType === 'dry' ? 'Dry O2' : 'Wet H2O'}
Crystal Orientation: <${state.orient}>
Final Thickness Calculated: ${state.lastResult ? state.lastResult.finalThickness_nm.toFixed(2) + ' nm' : 'Unknown'}
(Note: OxySim calculated this using Arrhenius parameters B and B/A).
`;

  const messages = [
    { role: 'system', content: OXYBOT_SYSTEM_PROMPT + stateContext },
    ...oxybotHistory
  ];

  const body = {
    messages: messages,
    model: 'openai'
  };

  const res = await fetch(FREE_AI_URL, {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify(body)
  });

  if (!res.ok) {
    throw new Error(`HTTP ${res.status}`);
  }

  const data = await res.json();
  const reply = data?.choices?.[0]?.message?.content;
  
  if (!reply) {
    throw new Error('No valid response received.');
  }
  
  return reply;
}

function appendChatMessage(role, text) {
  const container = document.getElementById('oxybot-messages');
  const div = document.createElement('div');
  div.className = role === 'user' ? 'user-msg' : 'bot-msg';

  if (role === 'bot') {
    div.innerHTML = renderMarkdown(text);
  } else {
    div.textContent = text;
  }

  container.appendChild(div);
  container.scrollTop = container.scrollHeight;
}

function showTypingIndicator() {
  const container = document.getElementById('oxybot-messages');
  const div = document.createElement('div');
  div.className = 'typing-indicator';
  div.id = 'oxybot-typing';
  div.innerHTML = '<span></span><span></span><span></span>';
  container.appendChild(div);
  container.scrollTop = container.scrollHeight;
  return div;
}

function removeTypingIndicator(el) {
  if (el && el.parentNode) el.parentNode.removeChild(el);
}

// Simple Markdown → HTML renderer (no external dependency)
function renderMarkdown(md) {
  let html = md;

  // Escape HTML (but preserve our markdown)
  html = html.replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');

  // Code blocks (```)
    html = html.replace(/```(\w*)\n([\s\S]*?)```/g, (_, lang, code) => {
      return `<pre><code>${code.trim()}</code></pre>`;
    });

    // Inline code
    html = html.replace(/`([^`]+)`/g, '<code>$1</code>');

    // Bold
    html = html.replace(/\*\*([^*]+)\*\*/g, '<strong>$1</strong>');

    // Italic
    html = html.replace(/\*([^*]+)\*/g, '<em>$1</em>');

    // Headers (### and ####)
    html = html.replace(/^#### (.+)$/gm, '<h4>$1</h4>');
    html = html.replace(/^### (.+)$/gm, '<h3>$1</h3>');

    // Unordered list items
    html = html.replace(/^[\*\-•] (.+)$/gm, '<li>$1</li>');

    // Ordered lists
    html = html.replace(/^\d+\. (.+)$/gm, '<li>$1</li>');

    // Wrap consecutive <li> in <ul>
    html = html.replace(/((?:<li>.*<\/li>\n?)+)/g, '<ul>$1</ul>');

    // Links [text](url)
    html = html.replace(/\[([^\]]+)\]\(([^)]+)\)/g, '<a href="$2" target="_blank" style="color:var(--accent-indigo);text-decoration:underline">$1</a>');

    // Paragraphs: split by double newlines
    html = html.split(/\n{2,}/).map(block => {
      const trimmed = block.trim();
      if (!trimmed) return '';
      // Don't wrap blocks that are already HTML elements
      if (trimmed.startsWith('<h') || trimmed.startsWith('<ul') || trimmed.startsWith('<ol') || trimmed.startsWith('<pre') || trimmed.startsWith('<li')) {
        return trimmed;
      }
      return `<p>${trimmed.replace(/\n/g, '<br>')}</p>`;
    }).join('');

    return html;
  }


  // ═══════════════════════════════════════════════════════════════
  // PART 13: INSTRUCTION MANUAL UI
  // ═══════════════════════════════════════════════════════════════

  function initInstructionManual() {
    const toggle = document.getElementById('manual-toggle');
    const modal = document.getElementById('manual-modal');
    const closeBtn = document.getElementById('manual-close');

    if (!toggle || !modal) return;

    // Open manual
    toggle.addEventListener('click', () => {
      modal.classList.remove('hidden');
    });

    // Close on X
    closeBtn.addEventListener('click', () => {
      modal.classList.add('hidden');
    });

    // Close on outside click
    modal.addEventListener('click', (e) => {
      if (e.target === modal) {
        modal.classList.add('hidden');
      }
    });

    // Close on Escape key
    document.addEventListener('keydown', (e) => {
      if (e.key === 'Escape' && !modal.classList.contains('hidden')) {
        modal.classList.add('hidden');
      }
    });
  }

  // ═══════════════════════════════════════════════════════════════
  // INITIALIZATION
  // ═══════════════════════════════════════════════════════════════

  document.addEventListener('DOMContentLoaded', () => {
    initUI();
    initOxyBot();
    initInstructionManual();
  });
