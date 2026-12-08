(()=>{
'use strict';
const D=JSON.parse(document.getElementById('experiment-data').textContent);
const $=id=>document.getElementById(id);
const palette={protein:'#7babb9',prediction:'#cf672f',crystal:'#176e76',residue:'#819c9f',highlight:'#477f99'};
const status=$('status');
let viewer,proteinModel,crystalModel,poseModels=[],baseView,mode='overview',current=0,spinning=false,revision=0;
let selectedResidues=new Set(D.keyResidues);
const pose=()=>D.poses[current];
const visibleNeighbors=()=>pose().neighbors.filter(a=>a.min_distance_A<=Number($('radius').value));
function message(text,error=false){status.textContent=text;status.classList.toggle('error',error);}
function download(text,name,type='text/plain;charset=utf-8'){
 const url=URL.createObjectURL(new Blob([text],{type}));const a=document.createElement('a');a.href=url;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(url),1000);
}
function csv(rows,keys){const escape=x=>'"'+String(x??'').replaceAll('"','""')+'"';return '\ufeff'+[keys.join(','),...rows.map(r=>keys.map(k=>escape(r[k])).join(','))].join('\r\n');}
function updateMetrics(){
 const p=pose();$('pose-title').textContent=`主实验 · 构象 ${p.rank}`;$('rmsd').textContent=p.rmsd.toFixed(3);$('score').textContent=p.score.toFixed(2);
 $('criterion').textContent=p.rmsd<2?'低于 2 Å，几何复现达标':'高于 2 Å，偏离实验构象';$('criterion').classList.toggle('warn',p.rmsd>=2);
 $('pose-select').value=String(current);$('prev-pose').disabled=current===0;$('next-pose').disabled=current===D.poses.length-1;
 document.querySelectorAll('[data-rank-row]').forEach(r=>r.classList.toggle('selected',Number(r.dataset.rankRow)===p.rank));
 $('contact-note').textContent=p.rank===1?'金色虚线：PHE 295 主链 N 至 E20 羰基 O，约 2.82 Å；仅为几何筛选的氢键候选。':'当前候选未做供受体角度筛选，因此不显示主结果的氢键虚线。';
 renderNeighbors();renderChart();
}
function renderNeighbors(){
 const container=$('neighbors');container.replaceChildren();const ns=visibleNeighbors();
 if(!ns.length){container.textContent='此半径内没有残基。';return;}
 for(const n of ns){
  const b=document.createElement('button');b.className='residue';b.type='button';b.setAttribute('aria-pressed',String(selectedResidues.has(n.resi)));
  const name=document.createElement('span'),dist=document.createElement('span');name.textContent=n.label;dist.textContent=n.min_distance_A.toFixed(2)+' Å';b.append(name,dist);
  b.title=`${n.chain}:${n.label} ${n.protein_atom} — E20 ${n.ligand_atom}`;
  b.addEventListener('click',()=>{const changeCamera=mode!=='pocket';selectedResidues=new Set([n.resi]);mode='pocket';$('labels').checked=true;syncMode();$('neighbor-detail').textContent=`${n.chain}:${n.label} ${n.protein_atom} 与 E20 ${n.ligand_atom}：${n.min_distance_A.toFixed(3)} Å。4 Å 内有 ${n.pairs_within_4A} 个重原子对。`;renderNeighbors();apply(changeCamera);});
  container.append(b);
 }
}
function elementStyle(color,radius=.18){return{stick:{radius,colorscheme:{C:color,N:'#356bb0',O:'#ce4647',S:'#d2b04b'}},sphere:{scale:.22,colorscheme:{C:color,N:'#356bb0',O:'#ce4647',S:'#d2b04b'}}};}
function syncMode(){document.querySelectorAll('[data-mode]').forEach(b=>{const selected=b.dataset.mode===mode;b.classList.toggle('active',selected);b.setAttribute('aria-pressed',String(selected));});}
function stopSpin(){spinning=false;if(viewer)viewer.spin(false);$('rotate').textContent='旋转';$('rotate').setAttribute('aria-pressed','false');}
function apply(camera=true){
 if(!viewer)return;
 const ticket=++revision,p=pose(),pm=poseModels[current],ns=visibleNeighbors(),residues=ns.map(a=>a.resi);
 viewer.removeAllLabels();viewer.removeAllShapes();viewer.removeAllSurfaces();viewer.setStyle({},{});viewer.setClickable({},false,()=>{});
 const opacity=1-Number($('opacity').value)/100;
 if(mode!=='overlay'){
  viewer.setStyle({model:proteinModel},{cartoon:{color:palette.protein,opacity:mode==='pocket'?.12:opacity,arrows:true}});
  if(mode==='pocket'){
   viewer.addStyle({model:proteinModel,resi:residues},elementStyle(palette.residue,.13));
   viewer.addStyle({model:proteinModel,resi:residues.filter(x=>selectedResidues.has(x))},elementStyle(palette.highlight,.19));
  }
 }
 viewer.setStyle({model:pm},elementStyle(palette.prediction,.21));
 if(mode==='overlay'){
  viewer.setStyle({model:crystalModel},{stick:{radius:.13,color:palette.crystal},sphere:{scale:.18,color:palette.crystal}});
  viewer.setStyle({model:pm},{stick:{radius:.13,color:palette.prediction},sphere:{scale:.18,color:palette.prediction}});
  if($('vectors').checked)for(const d of p.displacements)if(d.distance>=.20)viewer.addArrow({start:d.start,end:d.end,radius:.035,color:'#687f8c'});
 }
 if(mode==='pocket'&&p.rank===1){
  for(const c of D.contacts){viewer.addLine({start:c.start,end:c.end,color:'#a57b23',dashed:true,linewidth:3});if($('labels').checked)viewer.addLabel(c.distance.toFixed(2)+' Å',{position:{x:(c.start.x+c.end.x)/2,y:(c.start.y+c.end.y)/2,z:(c.start.z+c.end.z)/2},fontSize:14,fontColor:'#815a12',backgroundColor:'white',backgroundOpacity:.9,borderThickness:0});}
 }
 if($('labels').checked&&mode!=='overlay')for(const a of ns)if(selectedResidues.has(a.resi))viewer.addLabel(a.label,{position:a.position,fontSize:14,fontColor:'#2f4953',backgroundColor:'white',backgroundOpacity:.85,borderThickness:0,inFront:true});
 const clicked=a=>message(`${a.resn||'E20'} ${a.chain||'A'}:${a.resi||604} ${a.atom||a.elem} · (${a.x.toFixed(3)}, ${a.y.toFixed(3)}, ${a.z.toFixed(3)}) Å`);
 viewer.setClickable({model:pm},true,clicked);
 if(mode==='overlay')viewer.setClickable({model:crystalModel},true,clicked);
 else viewer.setClickable({model:proteinModel},true,clicked);
 if(camera){
  viewer.setView(baseView.slice());
  if(mode!=='overview')viewer.setView([...baseView.slice(0,4),...D.cameraQuaternion]);
  const selection=mode==='overview'?{model:proteinModel}:mode==='overlay'?{model:[crystalModel,pm]}:{or:[{model:pm},{model:proteinModel,resi:residues}]};
  viewer.zoomTo(selection,0);const aspect=Math.min(1,$('molecule').clientWidth/Math.max(1,$('molecule').clientHeight));viewer.zoom((mode==='overview'?.96:.82)*aspect);viewer.rotate(15,'x');viewer.rotate(8,'y');
 }
 viewer.render();message(`构象 ${p.rank} · ${mode==='overview'?'整体结构':mode==='pocket'?'结合口袋':'与晶体叠合'} · 拖动旋转，点击原子查看信息。`);
 if($('surface').checked&&mode!=='overlay'){
  message('正在计算蛋白表面…');
  const surface=viewer.addSurface(window['3Dmol'].SurfaceType.SAS,{opacity:Math.max(.12,opacity*.42),color:palette.protein},{model:proteinModel});
  Promise.resolve(surface).then(x=>{const id=x&&x.surfid!==undefined?x.surfid:x;if(ticket!==revision){if(id!==undefined)viewer.removeSurface(id);return;}viewer.render();message(`构象 ${p.rank} · 蛋白表面已显示；透明度可调。`);}).catch(e=>{if(ticket===revision)message('表面生成失败：'+e.message,true);});
 }
}
function choosePose(index,comparison=false){
 current=Math.max(0,Math.min(D.poses.length-1,index));selectedResidues=new Set(D.keyResidues);stopSpin();if(comparison)mode='overlay';syncMode();$('neighbor-detail').textContent='按残基与当前配体之间的最短重原子距离排序。';updateMetrics();apply();
}
function renderChart(){
 const svg=$('candidate-chart'),xmax=Math.max(4,Math.ceil(Math.max(...D.poses.map(p=>p.rmsd))/2)*2),ymin=Math.floor(Math.min(...D.poses.map(p=>p.score))*2)/2-.2,ymax=Math.ceil(Math.max(...D.poses.map(p=>p.score))*2)/2+.2;
 const X=x=>65+x/xmax*520,Y=y=>270-(y-ymin)/(ymax-ymin)*230;
 let s=`<rect x="65" y="40" width="${X(2)-65}" height="230" fill="#eef7f6"/><line x1="65" y1="270" x2="585" y2="270" stroke="#93a6b0"/><line x1="65" y1="40" x2="65" y2="270" stroke="#93a6b0"/>`;
 for(let x=0;x<=xmax;x+=2)s+=`<text x="${X(x)}" y="292" text-anchor="middle" font-size="14" fill="#607782">${x}</text>`;
 for(let y=Math.ceil(ymin);y<ymax;y++)s+=`<line x1="65" y1="${Y(y)}" x2="585" y2="${Y(y)}" stroke="#e0e8ec"/><text x="53" y="${Y(y)+5}" text-anchor="end" font-size="14" fill="#607782">${y}</text>`;
 s+=`<line x1="${X(2)}" y1="40" x2="${X(2)}" y2="270" stroke="#a37e45" stroke-dasharray="5 5"/><text x="${X(2)+7}" y="30" font-size="14" fill="#86672e">2 Å</text><text x="325" y="325" text-anchor="middle" font-size="15" fill="#46606e">RMSD / Å</text><text x="65" y="21" font-size="15" fill="#46606e">Vina / kcal·mol⁻¹</text>`;
 for(const p of D.poses){const active=p.rank===pose().rank;s+=`<circle class="point" data-rank="${p.rank}" cx="${X(p.rmsd)}" cy="${Y(p.score)}" r="${active?9:6}" fill="${active?palette.prediction:palette.crystal}" stroke="white" stroke-width="2" tabindex="0" role="button" aria-label="查看构象 ${p.rank}"><title>构象 ${p.rank}：${p.score.toFixed(3)} kcal/mol，${p.rmsd.toFixed(3)} Å</title></circle><text x="${X(p.rmsd)+10}" y="${Y(p.score)-8}" font-size="14" fill="#435e6a">${p.rank}</text>`;}
 svg.innerHTML=s;
 svg.querySelectorAll('[data-rank]').forEach(point=>{const select=()=>choosePose(Number(point.dataset.rank)-1,true);point.addEventListener('click',select);point.addEventListener('keydown',e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();select();}});});
}
function buildTables(){
 for(const [i,p] of D.poses.entries()){
  const option=document.createElement('option');option.value=String(i);option.textContent=`构象 ${p.rank} · ${p.score.toFixed(3)} kcal/mol · ${p.rmsd.toFixed(3)} Å`;$('pose-select').append(option);
  const tr=document.createElement('tr');tr.dataset.rankRow=String(p.rank);const td=document.createElement('td'),button=document.createElement('button');button.textContent='构象 '+p.rank;button.addEventListener('click',()=>choosePose(i,true));td.append(button);tr.append(td);
  for(const [text,num] of [[p.score.toFixed(3),true],[p.rmsd.toFixed(3),true],[p.rmsd<2?'低于':'高于',false]]){const cell=document.createElement('td');cell.textContent=text;if(num)cell.className='num';tr.append(cell);}$('pose-table').append(tr);
 }
 const r=D.robustness;
 if(r){
  const s=r.statistics;const stats=[[`${s.successes} / ${s.n}`,'第一名 RMSD 低于 2 Å'],[`${s.rmsd_min_A.toFixed(3)}–${s.rmsd_max_A.toFixed(3)} Å`,'五个种子的 RMSD 范围'],[`${s.rmsd_mean_A.toFixed(3)} ± ${s.rmsd_sample_sd_A.toFixed(3)} Å`,'均值 ± 样本标准差']];
  for(const [value,label] of stats){const div=document.createElement('div'),strong=document.createElement('strong'),span=document.createElement('span');strong.textContent=value;span.textContent=label;div.append(strong,span);$('robust-stats').append(div);}
  for(const row of r.runs){const tr=document.createElement('tr');for(const [value,num] of [[row.seed+(row.seed===2027?'（原实验）':''),false],[row.vina_score_kcal_mol.toFixed(3),true],[row.rmsd_A.toFixed(3),true],[row.success_below_2A?'低于':'高于',false]]){const td=document.createElement('td');td.textContent=value;if(num)td.className='num';tr.append(td);}$('seed-table').append(tr);}
  $('robust-scope').textContent='这组重复支持当前体系的采样稳定性。它仍只覆盖同一准备后的受体与配体，不等于跨体系验证，也不用于估计新任务的成功率。';
 }else $('robust-scope').textContent='重复实验尚无完整结果，本页不填写推测数据。';
}
function buildGallery(){
 for(const f of D.figures){
  const figure=document.createElement('figure');figure.className='figure';const button=document.createElement('button');button.type='button';button.setAttribute('aria-label','放大'+f.title);const im=document.createElement('img');im.src=f.src;im.alt=f.title;im.loading='lazy';button.append(im);button.addEventListener('click',()=>{$('figure-title').textContent=f.title;$('figure-image').src=f.src;$('figure-image').alt=f.title;$('figure-dialog').showModal();});
  const caption=document.createElement('figcaption'),title=document.createElement('span'),link=document.createElement('a');title.textContent=f.title;link.textContent='下载原图';link.download=f.file;link.href=f.src;caption.append(title,link);figure.append(button,caption);$('gallery').append(figure);
 }
 $('close-figure').addEventListener('click',()=>$('figure-dialog').close());
}
$('pose-count').textContent=String(D.poses.length);$('candidate-count').textContent=String(D.poses.length);buildTables();buildGallery();
try{
 const M=window['3Dmol'];M.setSyncSurface(true);viewer=M.createViewer($('molecule'),{backgroundColor:'white',antialias:true,orthographic:false});
 proteinModel=viewer.addModel(D.protein,'pdb');crystalModel=viewer.addModel(D.crystalSdf,'sdf');poseModels=D.poses.map(p=>viewer.addModel(p.sdf,'sdf'));
 for(const m of [crystalModel,...poseModels])m.selectedAtoms({}).forEach((a,i)=>{a.atom=D.ligandAtomNames[i];a.resn='E20';a.resi=604;a.chain='A';});
 baseView=viewer.getView().slice();
}catch(e){viewer=null;message('此浏览器无法显示 WebGL 三维结构。下方的计算结果、图像与导出仍可查看。'+e.message,true);for(const id of ['rotate','reset','export','labels','surface','vectors','opacity'])$(id).disabled=true;}
document.querySelectorAll('[data-mode]').forEach(b=>b.addEventListener('click',()=>{stopSpin();mode=b.dataset.mode;syncMode();apply();}));
$('pose-select').addEventListener('change',e=>choosePose(Number(e.target.value)));$('prev-pose').addEventListener('click',()=>choosePose(current-1));$('next-pose').addEventListener('click',()=>choosePose(current+1));
$('radius').addEventListener('change',()=>{renderNeighbors();apply();});
for(const id of ['labels','surface','vectors'])$(id).addEventListener('change',()=>apply(false));
$('opacity').addEventListener('input',()=>{$('opacity-value').value=$('opacity').value+'%';apply(false);});
$('rotate').addEventListener('click',()=>{if(!viewer)return;spinning=!spinning;viewer.spin(spinning?'y':false,.55);$('rotate').textContent=spinning?'停止旋转':'旋转';$('rotate').setAttribute('aria-pressed',String(spinning));});
$('reset').addEventListener('click',()=>{stopSpin();apply();});
$('export').addEventListener('click',()=>{if(!viewer)return;try{viewer.render();const a=document.createElement('a');a.href=viewer.pngURI();a.download=`4ey7-pose-${pose().rank}-${mode}.png`;a.click();}catch(e){message('导出失败：'+e.message,true);}});
$('export-pose').addEventListener('click',()=>download(pose().sdf,`4ey7-seed-2027-pose-${pose().rank}-heavy.sdf`,'chemical/x-mdl-sdfile'));
$('export-metrics').addEventListener('click',()=>download(csv(D.poses.map(p=>({rank:p.rank,vina_score_kcal_mol:p.score,rmsd_A:p.rmsd,below_2A:p.rmsd<2})),['rank','vina_score_kcal_mol','rmsd_A','below_2A']),'4ey7-pose-metrics.csv','text/csv;charset=utf-8'));
$('export-neighbors').addEventListener('click',()=>download(csv(pose().neighbors.map(n=>({rank:pose().rank,residue:n.label,chain:n.chain,protein_atom:n.protein_atom,ligand_atom:n.ligand_atom,min_distance_A:n.min_distance_A,pairs_within_4A:n.pairs_within_4A})),['rank','residue','chain','protein_atom','ligand_atom','min_distance_A','pairs_within_4A']),'4ey7-current-pose-neighbors-within-6A.csv','text/csv;charset=utf-8'));
$('export-report').addEventListener('click',()=>download(JSON.stringify({metrics:D.metrics,poses:D.poses.map(({sdf,...rest})=>rest),robustness:D.robustness},null,2),'4ey7-results.json','application/json'));
let resizeTimer;window.addEventListener('resize',()=>{clearTimeout(resizeTimer);resizeTimer=setTimeout(()=>{if(viewer){viewer.resize();apply();}},180);});
updateMetrics();apply();
})();
