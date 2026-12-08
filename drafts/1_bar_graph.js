//main equation:
//F(x,t,T) = (1-ßi)[λi F(xi', t+1, T) + (1-λi)F(xi'', t+1, T)]

//example dataset (Trout Lake, May 1992)
const trmay92_df = [
  { depth: 0,  temp: 8.9, chl: 10.6,  predators: 6.31, food_prob: 0.5 },
  { depth: 2,  temp: 8.8, chl: 11,    predators: 1.5,  food_prob: 0.5 },
  { depth: 4,  temp: 8.8, chl: 12.1,  predators: 0.9,  food_prob: 0.5 },
  { depth: 6,  temp: 8.7, chl: 12.4,  predators: 3.61, food_prob: 0.5 },
  { depth: 8,  temp: 8.2, chl: 12.8,  predators: 8.57, food_prob: 0.5 },
  { depth: 10, temp: 7.9, chl: 11.5,  predators: 13.52, food_prob: 0.5 },
  { depth: 12, temp: 6.7, chl: 9.8,   predators: 25.7, food_prob: 0.5 },
  { depth: 14, temp: 6.6, chl: 10.25, predators: 22.1, food_prob: 0.5 },
  { depth: 16, temp: 6.6, chl: 10.6,  predators: 21.2, food_prob: 0.5 },
  { depth: 18, temp: 6.4, chl: 10.6,  predators: 5.4,  food_prob: 0.5 },
  { depth: 20, temp: 6,   chl: 10.7,  predators: 1.4,  food_prob: 0.5 },
  { depth: 22, temp: 5.6, chl: 9,     predators: 1.4,  food_prob: 0.5 },
  { depth: 24, temp: 5.3, chl: 8.3,   predators: 1.8,  food_prob: 0.5 },
  { depth: 26, temp: 5.2, chl: 7.5,   predators: 3,    food_prob: 0.5 },
  { depth: 28, temp: 5.2, chl: 6.9,   predators: 4.5,  food_prob: 0.5 },
  { depth: 30, temp: 5.2, chl: 6,     predators: 0,    food_prob: 0.5 },
  { depth: 32, temp: 5.1, chl: 5.5,   predators: 0,    food_prob: 0.5 },
];

function luxToPPFD(lux, calibrationFactor = 0.0185) {
  return lux * calibrationFactor;
}

const n_timesteps = 12;
const critical = 5;
const capacity = 60;
const k = 0.48;
const light_day = luxToPPFD(105253);
const light_night = 0.15;

//setting the boundaries for size of Daphnia or flagging starvation
function chop(formula, lower, upper){
  let value;
  if (formula>upper){
    value=upper;
  }
  if (formula>=lower && formula<=upper){
    value=formula;
  }
  if (formula<lower){
    value=0;
  }
  return value;
}

//1 if Daphnia is alive, 0 if not
function critCompare(value, critical) {
  if (value>critical){
    return 1;
  } else {return 0};
}

//initialize fitness tables

//create an empty array for F0, filled with the number of sizes classes between x_crit and x_max in intervals of 5
function initFZero(x_crit, x_max){
  const n = (x_max-x_crit)/5+1;
  let F0= new Array(n).fill(0);
  return F0;
}

//starting F1 table
//create a table object F1 which matches depths with an aray for each size class. The array is filled with 1 and 0 indicating whether Daphnia at that size class at that depth is alive or not.
function initFOne (x_crit, x_max, patchDepths){
  const sizes = [];
  for (let x=x_crit; x<=x_max; x+=5) sizes.push(x);
  const F1={};
  for (const depth of patchDepths){
    F1[depth]=sizes.map(x=> critCompare(x,x_crit));
  }
  return F1;
}

//compute_v function
//alpha=baseline metabolic cost
//upsilon or Y=energetic value of food it ate
//lambda=probability of finding food
//beta=predation risk in a given patch
//xp1= size of Daphnia in previous timestep after ingesting food in a given patch and expending energy
//xp2=size of Daphnia in same previous timestep but with the probability of not finding food

function compute_v(x, alpha, beta, lambda, upsilon, x_crit, x_max, F1, depth){
  const idx = (x - x_crit)/5 //create index number to navigate f1

  const xfit = F1[depth][idx];
  //xfit used to locate fitness value at depth and index in F1

//calculating x' and x''.
  //x' is the outcome if food is found, x'' is the outcome if food is not found.
  const xp1 = chop(x-alpha+upsilon, x_crit, x_max);
  const xp2 = chop (x-alpha, x_crit, x_max);

  //retrieve info about x at depth from F1
  const idxUp=Math.min(idx+1, (x_max-x_crit)/5);
  const idxDown=Math.max(idx-1,0);

  //fitnesses at indexes higher and lower than x
  let fitxp1plus;
  if (xp1>=x){
    fitxp1plus= F1[depth][idxUp];
  } else {
    fitxp1plus = F1[depth][idxDown];
  }

  const fitxp2plus= F1[depth][idxDown];

  //interpolate fitness values

  //calculate a fraction representing how far xp1 is from x
  const prop_xp1= (xp1-x)/5;

  //estimate fitness at xp1
  const fitxp1 = ((fitxp1plus-xfit)* prop_xp1)+xfit;

  //calculate a fraction representing how far xp2 is from x
  const prop_xp2 = (xp2-x)/5;

  //estimate fitness at xp2
  const fitxp2 = ((fitxp2plus-xfit)* prop_xp2)+xfit;

  //fitness calculation

  //predation risk
  const surv_prob=1-beta;

  //average two possible futures (found food vs didn't, weighted by how likely each one is)
  const starv_prob=(lambda*fitxp1)+((1-lambda)*fitxp2);

  //predation risk * food probability
  const v = surv_prob * starv_prob;

  return v;
}

//get_patches function

function get_patches(data, depth, food_prob, fish_abun, chl, temp, k, lsurf, x){

  //Body length (mm) from weight (μg) - allometric power-law relationship
  const lengthx=Math.pow(10, (Math.log10(x)-Math.log10(10.674))/2.093);

  //create object organized by patch depth
  const grouped={};
  for (const row of data){
    //round depths to nearest 2m bin and add to object
    const patch = 2 * Math.round(row[depth]/2);
    (grouped[patch] ??=[]).push(row);
  }

    const data_sum={};
    for (const patch of Object.keys(grouped)){
      //create an array of all the environmental data in each row
      const rows = grouped[patch];
        //starting from 0, go through every row r in rows, and each time, add r[key] to the running total sum.
      const avg = key => rows.reduce((sum,r) => sum + r[key],0)/rows.length;
      data_sum[patch]={
        food_prob: avg(food_prob),
        predn: avg(fish_abun),
        chl: avg(chl),
        temp: avg(temp),
      };
    }

//define constants from pre-existing data
      const RDSAT = 0.16504;
      const RDHALF = 0.035;
      const SSPEED = 0.15;
      const HANDLE = 1.8;
      const PDENS = 10000;
      const ASSIM = 0.6;

    const data_out = [];
      for (const patch of Object.keys(data_sum)){
        //pull properties from object and assign each its own variable
        const fp = data_sum[patch].food_prob;
        const predn = data_sum[patch].predn;
        const chlVal = data_sum[patch].chl;
        const tempVal = data_sum[patch].temp;

        //calculations
        const Alpha=0.007 * Math.pow(x, 0.81) * (Math.exp(0.06931 * tempVal)/2);
        const Light = lsurf * Math.exp(-k*2*patch);
        const React = RDSAT * lengthx * (Light / (RDHALF + Light));
        const Denom1 = Math.PI * SSPEED * PDENS * HANDLE * Math.pow(React, 2) + 1e-100;
        const Frate = (1/ HANDLE) / (1+ (1 / Denom1));
        const Consum = Frate * (predn / 1000) * 108000;
        const Beta = Consum / PDENS;
        const Lambda = fp;
        const ups_coeff = (chlVal * (0.029 * tempVal - 0.028)) / (0.41 * (0.3 * chlVal + 0.42));
        const Upsilon = ASSIM * (ups_coeff * Math.pow(lengthx / 2, 2.43 - 0.044 * tempVal)) / 2;

        data_out.push({ patch: Number(patch), Alpha, Light, React, Denom1, Frate, Consum, Beta, Lambda, ups_coeff, Upsilon });
}
  return data_out;
}

//max_v function
//picks winning patch per size and records it

function max_v(x_crit, x_max, F0, D, F1, data, depth, food_prob, fish_abun, chl, temp, k, lsurf){
  //create copy of F1 with built-in JS structuredClone
  const F1_ref=structuredClone(F1);

  for (let x=x_crit; x<=x_max; x+=5){
    let u=(x-x_crit)/5;
    let vm=0; //max fitness found so far, for this size
    const patches=get_patches(data, depth, food_prob, fish_abun, chl, temp, k, lsurf, x);
    for (const i of patches){
      let v=compute_v(x, i.Alpha, i.Beta, i.Lambda, i.Upsilon, x_crit, x_max, F1, i.patch);
      F1_ref[i.patch][u]=v;
      if (v>vm){
        vm=v;
        F0[u]=v;
        D[u]=i.patch;
      }
    }
  }
  return {
    F1: F1_ref, F0, D
  };
}

//dvmsimulation function
//repeats across every timestep, walking backward from terminal condition

function dvmsimulation(n_timesteps, critical, capacity, data, depth, food_prob, fish_abun, chl, temp, k, lsurf){

  //Step 1- initialize fitness arrays

  const patchDepths = [...new Set(data.map(row=>2*Math.round(row[depth]/2)))];
  let F0=initFZero(critical, capacity);
  let D= initFZero(critical, capacity);
  let F1=initFOne(critical, capacity, patchDepths);

  const complete_output=[];

  //Step 2 - Iterate over timesteps, getting max fitness values

  for (let t=1; t<=n_timesteps; t++){
    ({F1, F0, D}=max_v(critical, capacity, F0, D, F1, data, depth, food_prob, fish_abun, chl, temp, k, lsurf));

    for (let x=critical; x<=capacity; x+=5){

      const u=(x-critical)/5;

      complete_output.push({Timestep: t, Size: x, Fitness: F0[u], Depth: D[u]});
    }
  }
  return complete_output;
}

// ============================================================
// Visualization functions (translated from singlecurvetable / dvmfigure)
// ============================================================

//normal probability density function - used to spread each Daphnia's
//optimal depth into a bell curve, same as R's dnorm()
function normalPDF(xVal, mean, sd) {
  const coeff = 1 / (sd * Math.sqrt(2 * Math.PI));
  return coeff * Math.exp(-((xVal - mean) ** 2) / (2 * sd * sd));
}

//singleCurveTable(): takes one full dvmsimulation output, finds the LAST
//timestep, and stacks a normal curve at every size class's optimal depth,
//then normalizes into a % of total population per depth bin.
function singleCurveTable(dvmsimResults, maxDepth) {
  const lastTimestep = Math.max(...dvmsimResults.map(r => r.Timestep));
  const finalRows = dvmsimResults.filter(r => r.Timestep === lastTimestep);

  const depths = [];
  for (let d = 0; d <= maxDepth; d += 2) depths.push(d);

  const sd = 3.841476; // from Sparkling Lake field data, Aug 6 1991

  const totals = new Array(depths.length).fill(0);
  for (const row of finalRows) {
    depths.forEach((d, i) => {
      totals[i] += normalPDF(d, row.Depth, sd);
    });
  }

  const sum = totals.reduce((a, b) => a + b, 0);
  return depths.map((d, i) => ({ depth: d, count: totals[i] / sum }));
}

//pulls the optimal depth for one specific size class out of a
//final-timestep result set (mirrors R's daphnia_day_lg / daphnia_day_sm)
function extractSizeDepth(finalRows, size) {
  const row = finalRows.find(r => r.Size === size);
  return row ? row.Depth : null;
}

// ============================================================
// p5.js sketch
// ============================================================

let dayCurve, nightCurve, maxDepth, maxCount;
let dayLg, daySm, nightLg, nightSm;

const dayColor = [220, 120, 60, 120];
const nightColor = [70, 130, 220, 120];
const dayMarker = [30, 90, 180];
const nightMarker = [180, 90, 30];

const chartLeft = 140;
const chartTop = 70;
const barMaxWidth = 300;
const rowHeight = 26;
const axisMax = 0.25;      // 25% - fixed scale ceiling
const axisTickStep = 0.05; // 5% increments

function setup() {
  // Run the model twice - once for day light, once for night light -
  // this is the piece DaphniaDVM's wrapper was doing that we hadn't built yet.
  const dayResults = dvmsimulation(n_timesteps, critical, capacity, trmay92_df,
    "depth", "food_prob", "predators", "chl", "temp", k, light_day);
  const nightResults = dvmsimulation(n_timesteps, critical, capacity, trmay92_df,
    "depth", "food_prob", "predators", "chl", "temp", k, light_night);

  maxDepth = Math.max(
    ...dayResults.map(r => r.Depth),
    ...nightResults.map(r => r.Depth)
  );

  dayCurve = singleCurveTable(dayResults, maxDepth);
  nightCurve = singleCurveTable(nightResults, maxDepth);

  maxCount = Math.max(
    ...dayCurve.map(r => r.count),
    ...nightCurve.map(r => r.count)
  );

  const dayFinal = dayResults.filter(r => r.Timestep === n_timesteps);
  const nightFinal = nightResults.filter(r => r.Timestep === n_timesteps);

  dayLg = extractSizeDepth(dayFinal, capacity);
  daySm = extractSizeDepth(dayFinal, critical + 5);
  nightLg = extractSizeDepth(nightFinal, capacity);
  nightSm = extractSizeDepth(nightFinal, critical + 5);

  const numRows = maxDepth / 2 + 1;
  createCanvas(560, chartTop + numRows * rowHeight + 80);
  noLoop(); // this is a static chart - no need to redraw every frame
}

function draw() {
  background(255);
  drawLegend();
  drawChart();
  drawAxisLabels();
}

function drawLegend() {
  fill(...dayColor.slice(0, 3));
  noStroke();
  rect(chartLeft, 20, 16, 16);
  fill(0);
  text("Day", chartLeft + 22, 32);

  fill(...nightColor.slice(0, 3));
  rect(chartLeft + 90, 20, 16, 16);
  fill(0);
  text("Night", chartLeft + 112, 32);
}

function drawChart() {
  const barHeight = rowHeight * 0.6;

  for (let i = 0; i < dayCurve.length; i++) {
    const depth = dayCurve[i].depth;
    const rowCenterY = chartTop + i * rowHeight + rowHeight / 2;

    // depth label
    noStroke();
    fill(0);
    textAlign(RIGHT, CENTER);
    text(depth + " m", chartLeft - 10, rowCenterY);

    // day bar
const dayWidth = (dayCurve[i].count / axisMax) * barMaxWidth;
fill(...dayColor);
rect(chartLeft, rowCenterY - barHeight / 2, dayWidth, barHeight);

// night bar (overlaid at same origin, semi-transparent, like R's position="identity")
const nightWidth = (nightCurve[i].count / axisMax) * barMaxWidth;
fill(...nightColor);
rect(chartLeft, rowCenterY - barHeight / 2, nightWidth, barHeight);

    // markers for the largest/smallest Daphnia's chosen depth this row
    drawMarkerIfMatch(depth, dayLg, rowCenterY - 6, dayMarker, 10);
    drawMarkerIfMatch(depth, daySm, rowCenterY - 6, dayMarker, 6);
    drawMarkerIfMatch(depth, nightLg, rowCenterY + 6, nightMarker, 10);
    drawMarkerIfMatch(depth, nightSm, rowCenterY + 6, nightMarker, 6);
  }
}

function drawMarkerIfMatch(rowDepth, targetDepth, y, colorArr, diameter) {
  if (targetDepth === rowDepth) {
    fill(...colorArr);
    noStroke();
    ellipse(chartLeft + barMaxWidth + 20, y, diameter, diameter);
  }
}

function drawAxisLabels() {
  const numRows = maxDepth / 2 + 1;
  const axisY = chartTop + numRows * rowHeight + 15;

  // x-axis scale line
  stroke(150);
  line(chartLeft, axisY, chartLeft + barMaxWidth, axisY);

  // tick marks + percentage labels (0%, 25%, 50%, 75%, 100% of the max bar)
 const numTicks = axisMax / axisTickStep; // 5
for (let i = 0; i <= numTicks; i++) {
  const value = i * axisTickStep;          // 0, 0.05, 0.10, 0.15, 0.20, 0.25
  const x = chartLeft + (value / axisMax) * barMaxWidth;
  stroke(150);
  line(x, axisY - 4, x, axisY + 4);
  noStroke();
  fill(0);
  text((value * 100).toFixed(0) + "%", x, axisY + 6);
}

  // axis title, placed below the tick labels
  noStroke();
  fill(0);
  textAlign(CENTER, TOP);
  text("Daphnia abundance (% of population)", chartLeft + barMaxWidth / 2, axisY + 26);

  push();
  translate(20, chartTop + numRows * rowHeight / 2);
  rotate(-HALF_PI);
  textAlign(CENTER, CENTER);
  text("Depth (m)", 0, 0);
  pop();
}
