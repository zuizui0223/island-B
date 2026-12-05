// Reproduce focused review figures; no new fits or protected inputs.
import fs from 'node:fs';
import path from 'node:path';
import {fileURLToPath} from 'node:url';
function render(f){const esc=s=>String(s).replace(/&/g,"&amp;").replace(/</g,"&lt;").replace(/>/g,"&gt;").replace(/"/g,"&quot;");
const W=1360,PW=650,PH=385,rows=Math.ceil(f.panels.length/2),H=124+rows*PH+85;let out=[];
const text=(x,y,s,cls="body",anchor="start")=>`<text x="${x}" y="${y}" class="${cls}" text-anchor="${anchor}">${esc(s)}</text>`;
const line=(x1,y1,x2,y2,stroke,sw=1,dash="")=>`<line x1="${x1}" y1="${y1}" x2="${x2}" y2="${y2}" stroke="${stroke}" stroke-width="${sw}" ${dash?`stroke-dasharray="${dash}"`:""}/>`;
const fmt=(v,d)=>v.toFixed(d).replace(/^-/, "−");
out.push(`<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" role="img"><title>${esc(f.title)}</title><desc>Author-review figure from frozen aggregate reports; no new biological analysis.</desc><style>text{font-family:Arial,Helvetica,sans-serif;fill:#18272d}.title{font-size:29px;font-weight:700}.kicker{font-size:15px;font-weight:700;letter-spacing:1px;fill:#47636b}.panel{font-size:20px;font-weight:700}.sub{font-size:14px;fill:#53646b}.body{font-size:15px}.value{font-size:14px;font-variant-numeric:tabular-nums}.tick{font-size:13px;fill:#53646b}.note{font-size:14px;fill:#53646b}</style><rect width="${W}" height="${H}" fill="white"/>`);
out.push(text(32,30,`ARTICLE B   /   FIGURE ${f.n}   /   AUTHOR REVIEW`,"kicker"),text(32,68,f.title,"title"));
f.panels.forEach((p,i)=>{let x=32+(i%2)*674,y=103+Math.floor(i/2)*PH;
out.push(`<g id="panel-${p.letter}">`,text(x,y+17,`${p.letter}  ${p.title}`,"panel"),text(x,y+42,p.sub,"sub"));
let X1=x+245,X2=x+510,axisY=y+310,top=y+60,sc=v=>X1+(v-p.min)/(p.max-p.min)*(X2-X1);
for(let t of p.ticks){let xx=sc(t);out.push(line(xx,top,xx,axisY,t===0?"#516970":"#dce4e6",t===0?1.6:1,t===0?"5 4":""),text(xx,axisY+19,String(t).replace(/^-/, "−"),"tick","middle"));}
out.push(line(X1,axisY,X2,axisY,"#6a7d82"));
let spacing=Math.min(61,222/Math.max(1,p.rows.length)),start=y+72+(222-spacing*p.rows.length)/2+spacing/2;
p.rows.forEach((r,j)=>{let yy=start+j*spacing,xx=sc(r.v);out.push(text(x+3,yy+5,r.label,"body"),text(x+PW-4,yy+5,fmt(r.v,p.digits),"value","end"));
if(r.lo!==null){let lo=sc(r.lo),hi=sc(r.hi);out.push(line(lo,yy,hi,yy,"#245d69",2.6),line(lo,yy-5,lo,yy+5,"#245d69",1.7),line(hi,yy-5,hi,yy+5,"#245d69",1.7),`<circle cx="${xx}" cy="${yy}" r="5.5" fill="#245d69"/>`);}else{out.push(`<circle cx="${xx}" cy="${yy}" r="5.5" fill="white" stroke="#245d69" stroke-width="2.3"/>`);} });
out.push(text(x,y+348,p.note,"note"),text(x+PW-4,y+368,p.source,"sub","end"),"</g>");});
let foot=103+rows*PH+8;out.push(line(32,foot-15,W-32,foot-15,"#c8d3d5"),...f.notes.map((s,i)=>text(32,foot+15+i*23,s,"note")),"</svg>");return out.join("\n")+"\n";}

function renderEnvelope(d) {
  const esc=s=>String(s).replace(/&/g,"&amp;").replace(/</g,"&lt;").replace(/>/g,"&gt;").replace(/"/g,"&quot;");
  const text=(x,y,s,cls="body",anchor="start")=>'<text x="'+x+'" y="'+y+'" class="'+cls+'" text-anchor="'+anchor+'">'+esc(s)+'</text>';
  const line=(x1,y1,x2,y2,stroke,sw=1,dash="")=>'<line x1="'+x1+'" y1="'+y1+'" x2="'+x2+'" y2="'+y2+'" stroke="'+stroke+'" stroke-width="'+sw+'"'+(dash?' stroke-dasharray="'+dash+'"':"")+'/>';
  const fmt=(v,n=2)=>v.toFixed(n).replace(/^-/,"−");
  if(d.admissible_subsets!==21682||d.islands!==35||d.disputed_records!==94||d.panels.length!==4)throw Error("frozen cohort");
  let o=['<svg xmlns="http://www.w3.org/2000/svg" width="1440" height="880" viewBox="0 0 1440 880" role="img"><title>Exact disputed-native membership and island-selection envelopes</title><desc>Deterministic minima and maxima, not confidence intervals. All regional rare neighbor-only bounds negative under both rarity definitions and weighting schemes.</desc><style>text{font-family:Arial,Helvetica,sans-serif;fill:#18272d}.kicker{font-size:15px;font-weight:700;letter-spacing:1px;fill:#47636b}.title{font-size:29px;font-weight:700}.sub{font-size:16px;fill:#42565e}.panel{font-size:19px;font-weight:700}.body{font-size:15px}.range{font-size:14px;font-variant-numeric:tabular-nums}.tick{font-size:13px;fill:#53646b}.note{font-size:15px;fill:#42565e}.em{font-size:15px;font-weight:700;fill:#245d69}</style><rect width="1440" height="880" fill="white"/>'];
  o.push(text(32,32,"ARTICLE B  /  FIGURE S3  /  AUTHOR REVIEW","kicker"),text(32,69,"Regional contrast under disputed native membership and island selection","title"),text(32,98,"Tropical minus northern midlatitude (68 originally ≥50% resolved islands); 15 genera","sub"),text(32,123,"94 disputed records · 35 core-eligible tropical islands · 3,348 island-local configurations · 21,682 admissible island subsets","sub"));
  let n=0;
  d.panels.forEach((p,i)=>{
    let x=32+(i%2)*720,y=160+Math.floor(i/2)*300,X1=x+190,X2=x+493,axisY=y+207;
    const sc=v=>+(X1+(v-p.domain[0])/(p.domain[1]-p.domain[0])*(X2-X1)).toFixed(4);
    if(p.rows.length!==4||p.domain[0]>=0||p.domain[1]<=0)throw Error("panel");
    o.push('<g id="panel-'+p.letter+'">',text(x,y,p.letter+"  "+p.title,"panel"),text(x,y+25,i<2?"One-axis increment above exact coverage":"Exact profile coverage; expanded horizontal scale","sub"));
    for(const v of p.ticks){o.push(line(sc(v),y+42,sc(v),axisY,v===0?"#516970":"#e0e6e8",v===0?1.7:1,v===0?"5 4":""),text(sc(v),axisY+20,String(v).replace(/^-/,"−"),"tick","middle"));}
    o.push(line(X1,axisY,X2,axisY,"#849398"));
    p.rows.forEach((r,j)=>{
      const [label,l,h,neg,pos,unknown]=r,lo=l*100,hi=h*100,yy=y+65+j*36;
      if(!(Number.isFinite(lo)&&Number.isFinite(hi)&&lo<=hi&&lo>=p.domain[0]&&hi<=p.domain[1]&&neg+pos+unknown===d.admissible_subsets))throw Error("invalid bound "+p.letter);
      if((hi<0)!==(neg===d.admissible_subsets)||(lo>0)!==(pos===d.admissible_subsets))throw Error("sign certification");
      const color=i<2?"#245d69":"#7b8790";
      o.push(text(x,yy+5,label),line(sc(lo),yy,sc(hi),yy,color,5),line(sc(lo),yy-5,sc(lo),yy+5,color,1.8),line(sc(hi),yy-5,sc(hi),yy+5,color,1.8),text(x+687,yy+5,fmt(lo)+" to "+fmt(hi),"range","end"));
      n++;
    });
    o.push(text((X1+X2)/2,axisY+44,"Regional difference (percentage points)","tick","middle"),text(x,y+277,i<2?"All 21,682 subset-specific ranges negative":i===2?"All 21,682 ranges negative; smaller magnitudes":"Paired exact response is not uniformly negative",i<2?"em":"note"),"</g>");
  });
  if(n!==16)throw Error("bound count");
  o.push(line(32,774,1408,774,"#c8d3d5"),text(32,802,"Lines are exact endpoint-specific minimum–maximum envelopes, not confidence intervals or independent replicates.","note"),text(32,825,"N: documented-native roster relative to fixed donor; N − B: paired difference from all-recorded roster. North held fixed.","note"),text(32,848,"Actual tropical ≥50% resolution support is only 15 islands / 8 blocks / 9 sources; the 30/10/10 inference gate remains unmet.","note"),"</svg>");
  return o.join("\n")+"\n";
}

const root=path.resolve(path.dirname(fileURLToPath(import.meta.url)),'..');
const dir=path.join(root,'figures/focused_review');
const input=JSON.parse(fs.readFileSync(path.join(dir,'inputs.json'),'utf8'));
const env=JSON.parse(fs.readFileSync(path.join(root,'figures/author_review/disputed_membership_envelope_inputs.json'),'utf8'));
let count=0;
function emit(n,svg){const f=path.join(dir,'figure_'+n+'.svg');if(process.argv.includes('--check')){if(fs.readFileSync(f,'utf8')!==svg)throw Error('SVG differs '+n);}else fs.writeFileSync(f,svg);}
for(const f of input.figures){for(const p of f.panels){for(const r of p.rows){if(!(p.min<=r.lo&&r.lo<=r.v&&r.v<=r.hi&&r.hi<=p.max))throw Error('interval bounds');count++;}for(const t of p.ticks){if(t<p.min||t>p.max)throw Error('tick bounds');}}emit(f.n,render(f));}
if(count!==48)throw Error('expected 48 interval triples');
emit(4,renderEnvelope(env).replace('FIGURE S3','FIGURE 4'));
console.log('Verified 48 reported interval triples and 16 exact deterministic ranges in four main figures.');
