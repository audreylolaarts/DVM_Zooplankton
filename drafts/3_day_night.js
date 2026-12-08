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
// p5.js sketch - animated day/night migration
// ============================================================

const populationSize = 40;

// colors match McAfee's thesis figure convention: day = red/orange, night = blue
const dayColor = [220, 120, 60];
const nightColor = [70, 130, 220];

const lakeLeft = 90;
const lakeRight = 390;
const lakeTop = 90;
const bandHeight = 26;

const minCircleDiameter = 4; // size at `critical` (smallest Daphnia)
const maxCircleDiameter = 20; // size at `capacity` (largest Daphnia)

const cycleSpeed = 0.01; // controls how fast day<->night oscillates

let numRows;
let daphniaIndividuals; // each: {size, diameter, x, dayY, nightY}

function setup() {
  // Run the model twice - once for day light, once for night light.
  // This part is UNCHANGED from before - dvmsimulation itself doesn't
  // know or care that its two results are about to be animated between.
  const dayResults = dvmsimulation(n_timesteps, critical, capacity, trmay92_df,
    "depth", "food_prob", "predators", "chl", "temp", k, light_day);
  const nightResults = dvmsimulation(n_timesteps, critical, capacity, trmay92_df,
    "depth", "food_prob", "predators", "chl", "temp", k, light_night);

  const maxDepth = Math.max(
    ...dayResults.map(r => r.Depth),
    ...nightResults.map(r => r.Depth)
  );
  numRows = maxDepth / 2 + 1;

  const dayFinal = dayResults.filter(r => r.Timestep === n_timesteps);
  const nightFinal = nightResults.filter(r => r.Timestep === n_timesteps);

  daphniaIndividuals = generateDaphniaIndividuals(dayFinal, nightFinal);

  createCanvas(500, lakeTop + numRows * bandHeight + 60);
  // no noLoop() this time - draw() needs to run every frame to animate
}

//splits `total` individuals as evenly as possible across `n` groups,
//so the counts always add up to exactly `total`
function evenSplit(total, n) {
  const base = Math.floor(total / n);
  const remainder = total % n;
  const counts = new Array(n).fill(base);
  for (let i = 0; i < remainder; i++) counts[i] += 1;
  return counts;
}

//builds one combined list of Daphnia individuals, each carrying its size,
//a fixed horizontal position, and BOTH a day depth and a night depth to
//animate between. dayFinal and nightFinal have matching size classes at
//the same indices (same critical/capacity/step range), so they're paired
//by position rather than searched for.
function generateDaphniaIndividuals(dayFinal, nightFinal) {
  const counts = evenSplit(populationSize, dayFinal.length);
  const individuals = [];

  dayFinal.forEach((dayRow, i) => {
    const nightRow = nightFinal[i];
    const count = counts[i];
    const diameter = map(dayRow.Size, critical, capacity, minCircleDiameter, maxCircleDiameter);
    const halfD = diameter / 2;

    const dayBandTop = lakeTop + (dayRow.Depth / 2) * bandHeight;
    const nightBandTop = lakeTop + (nightRow.Depth / 2) * bandHeight;

    for (let j = 0; j < count; j++) {
      individuals.push({
        size: dayRow.Size,
        diameter,
        x: random(lakeLeft + halfD + 1, lakeRight - halfD - 1),
        dayY: random(dayBandTop + halfD + 1, dayBandTop + bandHeight - halfD - 1),
        nightY: random(nightBandTop + halfD + 1, nightBandTop + bandHeight - halfD - 1),
      });
    }
  });

  return individuals;
}

function draw() {
  background(255);

  // oscillates smoothly 0 (day) -> 1 (night) -> 0 (day) -> ...
  const t = (sin(frameCount * cycleSpeed) + 1) / 2;

  drawLakeOutline();
  drawDepthLabels();
  drawLegend();
  drawSizeLegend();
  drawDaphnia(t);
}

function drawDaphnia(t) {
  noStroke();
  const blended = lerpColor(color(...dayColor), color(...nightColor), t);
  fill(blended);

  for (const d of daphniaIndividuals) {
    const y = lerp(d.dayY, d.nightY, t);
    ellipse(d.x, y, d.diameter, d.diameter);
  }
}

function drawLakeOutline() {
  noFill();
  stroke(120);
  rect(lakeLeft, lakeTop, lakeRight - lakeLeft, numRows * bandHeight);

  stroke(230);
  for (let i = 1; i < numRows; i++) {
    const y = lakeTop + i * bandHeight;
    line(lakeLeft, y, lakeRight, y);
  }
}

function drawDepthLabels() {
  noStroke();
  fill(0);
  textAlign(RIGHT, CENTER);
  for (let i = 0; i < numRows; i++) {
    const depth = i * 2;
    const y = lakeTop + i * bandHeight + bandHeight / 2;
    text(depth + " m", lakeLeft - 10, y);
  }
}

function drawLegend() {
  noStroke();
  fill(...dayColor);
  rect(lakeLeft, lakeTop - 60, 16, 16);
  fill(0);
  text("Day", lakeLeft + 22, lakeTop - 52);

  fill(...nightColor);
  rect(lakeLeft + 90, lakeTop - 60, 16, 16);
  fill(0);
  text("Night", lakeLeft + 112, lakeTop - 52);
}

function drawSizeLegend() {
  noStroke();
  fill(100);
  textAlign(LEFT, CENTER);

  const legendY = lakeTop - 25;

  ellipse(lakeLeft + 10, legendY, minCircleDiameter, minCircleDiameter);
  text(critical + " μg", lakeLeft + 24, legendY);

  ellipse(lakeLeft + 100, legendY, maxCircleDiameter, maxCircleDiameter);
  text(capacity + " μg", lakeLeft + 118, legendY);
}
