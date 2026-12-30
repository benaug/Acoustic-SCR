const fs=require('fs');
process.chdir(__dirname);
const src=fs.readFileSync('mobile-map.js','utf8'),json=fs.readFileSync('mobile-full.json','utf8');
const D=JSON.parse(json), {prepare,draw,W,H}=Function(src+'\n;return {prepare,draw,W,H}')();
const out='..';
fs.mkdirSync(out,{recursive:true});
fs.writeFileSync(out+'/Mobile-callers.html',fs.readFileSync('mobile-player.html','utf8').replace('/*RENDER*/',()=>src).replace('/*DATA*/null',()=>json))
if(process.argv.includes("--html"))process.exit();
const {createCanvas}=require('@napi-rs/canvas');
prepare(D);
const scale=0.8;
const canvas=createCanvas(W*scale,H*scale),c=canvas.getContext('2d');
c.scale(scale,scale);
const stride=process.argv.includes('--thin')?5:1;
const folder=stride===1?'mobile-frames':'mobile-thin';
fs.mkdirSync(folder,{recursive:true});
for(let i=stride-1;i<D.frames.length;i+=stride){
 let f=D.frames[i];
 if(f.ids.length!==f.u.length||f.ids.some(v=>!f.centers.some(([id])=>id===v)))throw Error("Unmatched ID")
 draw(c,D,i,'calls',true,true,-1,null,stride);
 fs.writeFileSync(folder+'/'+String(i).padStart(3,'0')+'.png',canvas.toBuffer('image/png'))
}
console.log('Rendered',D.frames.length/stride,W*scale,H*scale)
