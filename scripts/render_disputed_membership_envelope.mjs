// Exact deterministic range plot; not the point/CI renderer used by Figures 1–S2.
import fs from 'node:fs';
import path from 'node:path';
import {fileURLToPath} from 'node:url';
function render(d) {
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
const f=path.join(root,'figures/author_review');
const input=JSON.parse(fs.readFileSync(path.join(f,'disputed_membership_envelope_inputs.json'),'utf8'));
const svg=render(input),out=path.join(f,'figure_S3.svg');
if(process.argv.includes('--check')) {if(fs.readFileSync(out,'utf8')!==svg)throw Error('SVG differs');} else fs.writeFileSync(out,svg);
console.log('Validated 16 deterministic min–max ranges in four panels.');
