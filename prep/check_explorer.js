/* Data/parser checks with the pinned library. No browser or WebGL is started. */
const fs=require('fs'),path=require('path'),vm=require('vm'),assert=require('assert');
const ROOT=path.resolve(__dirname,'..');
const html=fs.readFileSync(path.join(ROOT,'preview.html'),'utf8');
const embedded=html.match(/<script id="experiment-data" type="application\/json">([\s\S]*?)<\/script>/);
assert(embedded,'Embedded scientific data is missing');
const D=JSON.parse(embedded[1]);
const ids=[...html.matchAll(/\bid="([^"]+)"/g)].map(x=>x[1]);
assert.equal(ids.length,new Set(ids).size,'Duplicate HTML IDs');
const app=fs.readFileSync(path.join(ROOT,'prep/preview.app.js'),'utf8');
for(const m of app.matchAll(/\$\('([^']+)'\)/g))assert(ids.includes(m[1]),'Missing control '+m[1]);
new vm.Script(app,{filename:'preview.app.js'});
global.window=globalThis;
global.navigator={userAgent:'node-scientific-data-check'};
global.document={currentScript:null,readyState:'loading',addEventListener(){},querySelectorAll(){return[];}};
const M=require(path.join(ROOT,'preview/vendor/3Dmol-min.js'));
// GLModel parsers and GLViewer atom selection do not need a renderer.
const selectionEngine=Object.create(M.GLViewer.prototype);selectionEngine.models=[];
function add(data,format){const model=new M.GLModel(selectionEngine.models.length,{},selectionEngine);selectionEngine.models.push(model);model.addMolData(data,format);return model;}
const protein=add(D.protein,'pdb'),reference=add(D.crystalSdf,'sdf');
const models=D.poses.map(p=>add(p.sdf,'sdf'));
assert.equal(protein.selectedAtoms({}).length,4130);
assert.equal(reference.selectedAtoms({}).length,28);
assert.equal(D.poses.length,D.metrics.poseCount);
const checks=[];
for(const [i,p] of D.poses.entries()){
 const model=models[i],atoms=model.selectedAtoms({});assert.equal(atoms.length,28);
 assert.equal(atoms.reduce((n,a)=>n+a.bonds.length,0)/2,31,'Ligand bond graph differs');
 const overlay=selectionEngine.getAtomsFromSel({model:[reference,model]});assert.equal(overlay.length,56);
 const residues=p.neighbors.filter(a=>a.min_distance_A<=5).map(a=>a.resi);
 const pocket=selectionEngine.getAtomsFromSel({or:[{model},{model:protein,resi:residues}]});
 const expected=28+protein.selectedAtoms({resi:residues}).length;assert.equal(pocket.length,expected,'Pocket camera selection differs');
 for(const n of p.neighbors){
  const aa=protein.selectedAtoms({chain:n.chain,resi:n.resi,resn:n.resn});let minimum=Infinity,pairs=0;
  for(const a of aa)for(const b of atoms){const distance=Math.hypot(a.x-b.x,a.y-b.y,a.z-b.z);minimum=Math.min(minimum,distance);if(distance<=4)pairs++;}
  assert(Math.abs(minimum-n.min_distance_A)<1e-8,'Embedded residue distance differs');assert.equal(pairs,n.pairs_within_4A);
 }
 const rmsd=Math.sqrt(p.displacements.reduce((sum,a)=>sum+['x','y','z'].reduce((n,k)=>n+(a.start[k]-a.end[k])**2,0),0)/28);
 assert(Math.abs(rmsd-p.rmsd)<1e-8,'Embedded RMSD differs from its coordinates');
 const xs=pocket.map(a=>a.x),ys=pocket.map(a=>a.y),zs=pocket.map(a=>a.z);
 assert([...xs,...ys,...zs].every(Number.isFinite));
 checks.push({rank:p.rank,heavy_atoms:atoms.length,bonds:31,overlay_atoms:overlay.length,pocket_atoms:pocket.length,embedded_rmsd_A:rmsd});
}
assert.equal(D.robustness.runs.length,5);
const values=D.robustness.runs.map(r=>r.rmsd_A),mean=values.reduce((a,b)=>a+b,0)/values.length;
assert(Math.abs(mean-D.robustness.statistics.rmsd_mean_A)<1e-10);
assert.equal(D.figures.length,4);
for(const f of D.figures)assert(f.src.startsWith('data:image/png;base64,'));
const report={pinned_library:'3Dmol.js 3.0.0',html_controls_exist:true,javascript_syntax_valid:true,
 parser_and_selection_checked:true,pose_checks:checks,repeat_statistics_checked:true,embedded_figures:4,
 browser_or_webgl_started:false,scope:'Data parsing, molecular graphs, selection logic, embedded values and JavaScript syntax only. This does not verify WebGL rendering or browser interactions.'};
fs.writeFileSync(path.join(ROOT,'logs/explorer_data_validation.json'),JSON.stringify(report,null,2)+'\n');
console.log(JSON.stringify({poses:checks.length,all_heavy_atom_counts_and_graphs_match:true,overlay_and_pocket_selection_checked:true,control_references_checked:true,webgl_rendering_checked:false},null,2));
