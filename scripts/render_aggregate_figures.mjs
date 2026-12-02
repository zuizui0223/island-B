// Deterministic aggregate graphics; no protected inputs or statistical refit.
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
function validate(input){let n=0;for(const f of input.figures){if(f.panels.length<2||f.panels.length>4)throw Error("panel count");for(const p of f.panels){for(const x of p.rows){n++;if(!Number.isFinite(x.v)||x.v<p.min||x.v>p.max)throw Error("value bounds "+x.label);if((x.lo===null)!==(x.hi===null))throw Error("incomplete interval");if(x.lo!==null&&!(p.min<=x.lo&&x.lo<=x.v&&x.v<=x.hi&&x.hi<=p.max))throw Error("interval bounds "+x.label);}for(const t of p.ticks)if(t<p.min||t>p.max)throw Error("tick bounds");}}
const close=(a,b,tol=0.000011)=>{if(Math.abs(a-b)>tol)throw Error("accounting mismatch "+a+" "+b);};
for(const p of input.figures[2].panels)close(p.rows[0].v,p.rows[1].v+p.rows[2].v);
const f4=input.figures[3].panels;close(f4[1].rows[0].v,f4[1].rows[1].v+f4[1].rows[2].v);close(f4[2].rows[2].v,f4[2].rows[0].v+f4[2].rows[1].v);
const d=input.figures[4].panels[3].rows;close(d[4].v,d.slice(0,4).reduce((s,r)=>s+r.v,0));return n;}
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
for(let t of p.ticks){let xx=sc(t);out.push(line(xx,top,xx,axisY,t===0?"#516970":"#dce4e6",t===0?1.6:1,t===0?"5 4":""),text(xx,axisY+19,fmt(t,Math.abs(t)>=1||p.max>=10?0:2),"tick","middle"));}
out.push(line(X1,axisY,X2,axisY,"#6a7d82"));
let spacing=Math.min(61,222/Math.max(1,p.rows.length)),start=y+72+(222-spacing*p.rows.length)/2+spacing/2;
p.rows.forEach((r,j)=>{let yy=start+j*spacing,xx=sc(r.v);out.push(text(x+3,yy+5,r.label,"body"),text(x+PW-4,yy+5,fmt(r.v,p.digits),"value","end"));
if(r.lo!==null){let lo=sc(r.lo),hi=sc(r.hi);out.push(line(lo,yy,hi,yy,"#245d69",2.6),line(lo,yy-5,lo,yy+5,"#245d69",1.7),line(hi,yy-5,hi,yy+5,"#245d69",1.7),`<circle cx="${xx}" cy="${yy}" r="5.5" fill="#245d69"/>`);}else{out.push(`<circle cx="${xx}" cy="${yy}" r="5.5" fill="white" stroke="#245d69" stroke-width="2.3"/>`);} });
out.push(text(x,y+348,p.note,"note"),text(x+PW-4,y+368,p.source,"sub","end"),"</g>");});
let foot=103+rows*PH+8;out.push(line(32,foot-15,W-32,foot-15,"#c8d3d5"),...f.notes.map((s,i)=>text(32,foot+15+i*23,s,"note")),"</svg>");return out.join("\n")+"\n";}
const input=JSON.parse(fs.readFileSync(path.join(root,'figures/author_review/aggregate_inputs.json'),'utf8'));
const n=validate(input);
for(const f of input.figures){const dest=path.join(root,'figures/author_review',`figure_${f.n}.svg`);const body=render(f);if(process.argv.includes('--check')){if(fs.readFileSync(dest,'utf8')!==body)throw Error('SVG differs: '+dest);}else fs.writeFileSync(dest,body);}
console.log(`Validated ${n} plotted values across ${input.figures.length} figures.`);
