// Reproduce focused author-review figures at 180 mm width; no new fits or protected inputs.
import fs from 'node:fs';
import path from 'node:path';
import {fileURLToPath} from 'node:url';

const W=900,H=1360,WIDTH_MM=180,HEIGHT_MM=272,LEFT=32,RIGHT=868;
const esc=s=>String(s).replace(/&/g,"&amp;").replace(/</g,"&lt;").replace(/>/g,"&gt;").replace(/"/g,"&quot;");
const text=(x,y,s,cls="body",anchor="start")=>'<text x="'+x+'" y="'+y+'" class="'+cls+'" text-anchor="'+anchor+'">'+esc(s)+'</text>';
const line=(x1,y1,x2,y2,stroke,sw=1,dash="")=>'<line x1="'+x1+'" y1="'+y1+'" x2="'+x2+'" y2="'+y2+'" stroke="'+stroke+'" stroke-width="'+sw+'"'+(dash?' stroke-dasharray="'+dash+'"':"")+'/>';
const fmt=(v,n)=>v.toFixed(n).replace(/^-/,"−");
function wrap(s,max=110){
  const lines=[];let current="";
  for(const word of String(s).split(/\s+/)){
    if(current && (current+" "+word).length>max){lines.push(current);current=word;}
    else current+=(current?" ":"")+word;
  }
  if(current)lines.push(current);
  return lines;
}
function addLines(out,x,y,strings,cls="note",leading=18,max=110){
  let n=0;
  for(const s of strings)for(const row of wrap(s,max))out.push(text(x,y+leading*n++,row,cls));
  return n;
}
const styles='text{font-family:Arial,Helvetica,sans-serif;fill:#18272d}.title{font-size:29px;font-weight:700}.kicker{font-size:15px;font-weight:700;letter-spacing:1px;fill:#47636b}.panel{font-size:20px;font-weight:700}.sub{font-size:14px;fill:#53646b}.body{font-size:15px}.value,.range{font-size:14px;font-variant-numeric:tabular-nums}.tick{font-size:13px;fill:#53646b}.note{font-size:14px;fill:#53646b}.em{font-size:15px;font-weight:700;fill:#245d69}';
function startSvg(title,desc){
  return ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 '+W+' '+H+'" width="'+WIDTH_MM+'mm" height="'+HEIGHT_MM+'mm" role="img"><title>'+esc(title)+'</title><desc>'+esc(desc)+'</desc><style>'+styles+'</style><rect width="'+W+'" height="'+H+'" fill="white"/>'];
}
function header(out,n,title){
  out.push(text(LEFT,30,'ARTICLE B   /   FIGURE '+n+'   /   AUTHOR REVIEW','kicker'));
  addLines(out,LEFT,68,[title],"title",34,52);
}
function render(f){
  const out=startSvg(f.title,'Author-review figure at 180 mm width from frozen aggregate reports; no new biological analysis.');
  header(out,f.n,f.title);
  const PH=278,TOP=126;
  f.panels.forEach((p,i)=>{
    const x=LEFT,y=TOP+i*PH,X1=310,X2=725,axisY=y+190,top=y+38;
    const sc=v=>X1+(v-p.min)/(p.max-p.min)*(X2-X1);
    out.push('<g id="panel-'+p.letter+'">',text(x,y,p.letter+'  '+p.title,'panel'),text(x,y+23,p.sub,'sub'));
    for(const t of p.ticks){
      const xx=sc(t);
      out.push(line(xx,top,xx,axisY,t===0?'#516970':'#dce4e6',t===0?1.6:1,t===0?'5 4':""),text(xx,axisY+19,String(t).replace(/^-/,'−'),'tick','middle'));
    }
    out.push(line(X1,axisY,X2,axisY,'#6a7d82'));
    const spacing=39,start=y+57;
    p.rows.forEach((r,j)=>{
      const yy=start+j*spacing,xx=sc(r.v);
      out.push(text(x+3,yy+5,r.label,'body'),text(RIGHT,yy+5,fmt(r.v,p.digits),'value','end'));
      if(r.lo!==null){
        const lo=sc(r.lo),hi=sc(r.hi);
        out.push(line(lo,yy,hi,yy,'#245d69',2.6),line(lo,yy-5,lo,yy+5,'#245d69',1.7),line(hi,yy-5,hi,yy+5,'#245d69',1.7),'<circle cx="'+xx+'" cy="'+yy+'" r="5.5" fill="#245d69"/>');
      }else out.push('<circle cx="'+xx+'" cy="'+yy+'" r="5.5" fill="white" stroke="#245d69" stroke-width="2.3"/>');
    });
    out.push(text(x,y+232,p.note,'note'),text(RIGHT,y+252,p.source,'sub','end'),'</g>');
  });
  out.push(line(LEFT,1230,RIGHT,1230,'#c8d3d5'));
  const footerLines=addLines(out,LEFT,1253,f.notes,"note",18,110);
  if(1253+18*(footerLines-1)>H-24)throw Error('footer exceeds fixed author-review page');
  out.push('</svg>');
  return out.join('\n')+'\n';
}
function renderEnvelope(d){
  if(d.admissible_subsets!==21682||d.islands!==35||d.disputed_records!==94||d.panels.length!==4)throw Error('frozen cohort');
  const out=startSvg('Exact disputed-native membership and island-selection envelopes','Deterministic minima and maxima, not confidence intervals. All regional rare neighbor-only bounds negative under both rarity definitions and weighting schemes.');
  header(out,4,'Regional contrast under disputed native membership and island selection');
  out.push(text(LEFT,128,'Tropical minus northern midlatitude (68 originally ≥50% resolved islands); 15 genera','sub'));
  addLines(out,LEFT,150,['94 disputed records · 35 core-eligible tropical islands · 3,348 island-local configurations · 21,682 admissible island subsets'],"sub",18,105);
  let n=0;
  d.panels.forEach((p,i)=>{
    const x=LEFT,y=204+i*250,X1=310,X2=725,axisY=y+160;
    const sc=v=>+(X1+(v-p.domain[0])/(p.domain[1]-p.domain[0])*(X2-X1)).toFixed(4);
    if(p.rows.length!==4||p.domain[0]>=0||p.domain[1]<=0)throw Error('panel');
    out.push('<g id="panel-'+p.letter+'">',text(x,y,p.letter+'  '+p.title,'panel'),text(x,y+23,i<2?'One-axis increment above exact coverage':'Exact profile coverage; expanded horizontal scale','sub'));
    for(const v of p.ticks)out.push(line(sc(v),y+34,sc(v),axisY,v===0?'#516970':'#e0e6e8',v===0?1.7:1,v===0?'5 4':""),text(sc(v),axisY+19,String(v).replace(/^-/,'−'),'tick','middle'));
    out.push(line(X1,axisY,X2,axisY,'#849398'));
    p.rows.forEach((r,j)=>{
      const [label,l,h,neg,pos,unknown]=r,lo=l*100,hi=h*100,yy=y+50+j*32;
      if(!(Number.isFinite(lo)&&Number.isFinite(hi)&&lo<=hi&&lo>=p.domain[0]&&hi<=p.domain[1]&&neg+pos+unknown===d.admissible_subsets))throw Error('invalid bound '+p.letter);
      if((hi<0)!==(neg===d.admissible_subsets)||(lo>0)!==(pos===d.admissible_subsets))throw Error('sign certification');
      const color=i<2?'#245d69':'#7b8790';
      out.push(text(x,yy+5,label),line(sc(lo),yy,sc(hi),yy,color,5),line(sc(lo),yy-5,sc(lo),yy+5,color,1.8),line(sc(hi),yy-5,sc(hi),yy+5,color,1.8),text(RIGHT,yy+5,fmt(lo,2)+' to '+fmt(hi,2),'range','end'));
      n++;
    });
    out.push(text((X1+X2)/2,axisY+41,'Regional difference (percentage points)','tick','middle'),text(x,y+225,i<2?'All 21,682 subset-specific ranges negative':i===2?'All 21,682 ranges negative; smaller magnitudes':'Paired exact response is not uniformly negative',i<2?'em':'note'),'</g>');
  });
  if(n!==16)throw Error('bound count');
  out.push(line(LEFT,1208,RIGHT,1208,'#c8d3d5'));
  const footerLines=addLines(out,LEFT,1231,[
    'Lines are exact endpoint-specific minimum–maximum envelopes, not confidence intervals or independent replicates.',
    'N: documented-native roster relative to fixed donor; N − B: paired difference from all-recorded roster. North held fixed.',
    'Actual tropical ≥50% resolution support is only 15 islands / 8 blocks / 9 sources; the 30/10/10 inference gate remains unmet.'
  ],"note",18,110);
  if(1231+18*(footerLines-1)>H-24)throw Error('envelope footer exceeds fixed author-review page');
  out.push('</svg>');
  return out.join('\n')+'\n';
}

const root=path.resolve(path.dirname(fileURLToPath(import.meta.url)),'..');
const dir=path.join(root,'figures/focused_review');
const input=JSON.parse(fs.readFileSync(path.join(dir,'inputs.json'),'utf8'));
const env=JSON.parse(fs.readFileSync(path.join(root,'figures/author_review/disputed_membership_envelope_inputs.json'),'utf8'));
let count=0;
function emit(n,svg){
  const f=path.join(dir,'figure_'+n+'.svg');
  if(process.argv.includes('--check')){if(fs.readFileSync(f,'utf8')!==svg)throw Error('SVG differs '+n);}
  else fs.writeFileSync(f,svg);
}
for(const f of input.figures){
  if(f.panels.length!==4)throw Error('expected four panels');
  for(const p of f.panels){
    if(p.rows.length!==4)throw Error('expected four rows');
    for(const r of p.rows){if(!(p.min<=r.lo&&r.lo<=r.v&&r.v<=r.hi&&r.hi<=p.max))throw Error('interval bounds');count++;}
    for(const t of p.ticks)if(t<p.min||t>p.max)throw Error('tick bounds');
  }
  emit(f.n,render(f));
}
if(count!==48)throw Error('expected 48 interval triples');
emit(4,renderEnvelope(env));
console.log('Verified 48 reported interval triples and 16 exact deterministic ranges in four 180 mm author-review figures.');
