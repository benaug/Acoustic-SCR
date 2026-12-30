const W=1330,H=930, ink='#10253b', grey='#526a7e', blue='#057fc5',orange='#df631c',spl='#00816c',mer='#a63286',steel='#a8b9c7',soft='#e3eaf0',dark='#0d2033';
const px=x=>459+(x-5)*45.5, py=y=>461-(y-5)*45.5;
function prepare(data){
 data.frames.forEach(f=>{
   f.N=f.centers.length; f.obs=new Set(f.ids.slice(0,data.nDetected)).size;
   f.splits=f.events.filter(e=>e[0]>0).length;f.merges=f.events.length-f.splits;
 })
}
function draw(c,D,idx,mode='calls',mark=true,showMiss=true,sel=-1,spot=null,stride=1){
 const F=D.frames,f=F[idx],n=D.nDetected,centerMode=mode==='counts',chosen=sel<0?-1:f.ids[sel];
 const font='"Segoe UI",Arial,sans-serif';
 function text(t,x,y,size=18,col=ink,w=400,align='left',mono=false){
 c.fillStyle=col;c.textAlign=align;c.textBaseline='middle';c.font=w+' '+size+'px '+(mono?'"Consolas",monospace':font);c.fillText(String(t),x,y)}
 function line(x,y,u,v,col,d=1){c.beginPath();c.moveTo(x,y);c.lineTo(u,v);c.lineWidth=d;c.strokeStyle=col;c.stroke()}
 function rect(x,y,w,h,col){c.fillStyle=col;c.fillRect(x,y,w,h)}
 function cir(x,y,r,fill,stroke,sw=1){c.beginPath();c.arc(x,y,r,0,2*Math.PI);if(fill){c.fillStyle=fill;c.fill()}if(stroke){c.lineWidth=sw;c.strokeStyle=stroke;c.stroke()}}
 function cross(x,y){let a=4.9;for(let h of [-1,1])line(x-a,y-a*h,x+a,y+a*h,'#576d7d',1.75)}
 const P=f.centers.reduce((o,[id,x,y])=>(o[id]=[px(x),py(y)],o),{}),U=f.u.map(([x,y])=>[px(x),py(y)]);
 let counts={},det={},marks={};
 f.ids.forEach((id,j)=>{counts[id]=(counts[id]||0)+1;if(j<n)det[id]=(det[id]||0)+1});
 // Highlight the final outcome only if the proposal's two anchor assignments still agree.
 for(const [kind,g,h,a,b] of f.events){
   delete marks[g];delete marks[h];
   if(f.ids[a-1]===g&&f.ids[b-1]===(kind===1?h:g)){
    marks[g]=kind;if(kind===1)marks[h]=kind;
   }
 }
 const fade=(id)=>spot?(spot.includes(id)?1:.17):chosen<0||chosen===id?1:.11;
 c.save();c.lineCap='round';c.lineJoin='round';
 rect(0,0,W,H,'#ffffff');rect(918,0,W-918,H,'#f4f7fa');rect(918,0,1,H,'#d5e0e8');
 rect(95,97,728,728,'#fbfcfd');
 for(let t=-2;t<=12;t+=2){
  const x=px(t),y=py(t);
  line(x,97,x,825,'#e8eef3');line(95,y,823,y,'#e8eef3');
  text(t,x,891,16,grey,500,'center');text(t,43,y,16,grey,500,'right');
 }
 c.lineWidth=1.4;c.strokeStyle='#b0bfcc';c.strokeRect(95,97,728,728);
 text('X',459,915,16,grey,600,'center');text('Y',14,461,16,grey,600,'center');
 text('STATE SPACE',59,30,15,grey,700);
 text(D.X.length+' recorders    /    '+D.hits.length+' detections    /    '+n+' distinct detected calls',859,30,17,grey,500,'right');
 function edges(high){
  for(let [k,r] of D.hits){
   let id=f.ids[k-1];if((id===chosen)!==high)continue;
   c.globalAlpha=high?.87:fade(id)*.63;
   let [a,b]=D.X[r-1],[x,y]=centerMode?P[id]:U[k-1];
   line(px(a),py(b),x,y,high?blue:'#668dad',high?2.8:1.55);
  }
 }
 edges(false);edges(true);c.globalAlpha=1;
 for(const [x,y] of D.X)cross(px(x),py(y));
 if(!centerMode){
  c.setLineDash([2,3.25]);
  for(let j=f.ids.length-1;j>=0;j--){
   if(j>=n&&!showMiss)continue;
   let id=f.ids[j],[u,v]=U[j],[x,y]=P[id];
   c.globalAlpha=fade(id)*.83;
   line(x,y,u,v,id===chosen?dark:'#485969',id===chosen?2.1:1.3)
  }
  c.setLineDash([]);
  for(let j=f.ids.length-1;j>=0;j--){
   if(j>=n&&!showMiss)continue;
   let id=f.ids[j],[u,v]=U[j];c.globalAlpha=fade(id);
   cir(u,v,j<n?4.7:4.15,j<n?blue:orange,'#ffffff',.95)
  }
 }
 c.globalAlpha=1;
 for(let [id] of f.centers){
  const [x,y]=P[id];c.globalAlpha=fade(id);
  let r=centerMode?10.7:6.5;
  if(centerMode){
   cir(x,y,r,det[id]?blue:orange,'#ffffff',1.5);text(counts[id]||0,x,y-.3,12.8,'white',700,'center');
  }else cir(x,y,r,'#0b1929','white',1.7);
  if(stride===1&&mark&&marks[id]&&(!spot||spot.includes(id))){
   const tone=marks[id]===1?spl:mer;
   cir(x,y,r+4,null,'white',4.5);cir(x,y,r+4,null,tone,2.9)
  }
  if(chosen===id)cir(x,y,r+10,null,ink,1.7)
 }
 c.globalAlpha=1;
 if(sel>=0&&sel<n&&!centerMode){
  let [x,y]=U[sel];cir(x,y,8.8,null,'white',4);cir(x,y,8.8,null,blue,2.5);cir(x,y,4.6,blue,'white',1.2)
 }
 const L=951,R=1297;
 function rule(y){line(L,y,R,y,'#d0dde6',1.2)}
 function label(t,y){text(t,L,y,14.7,grey,700)}
 function pair(t,val,y,col=ink){text(t,L,y,18.5,col,500);text(val,R,y,21,col,700,'right',true)}
 text('ACOUSTIC SCR     /     UNKNOWN ID',L,40,16,blue,700);
 text('Mobile callers',L-1,87,41,ink,700);
 text('MCMC iteration',L,137,20,grey,500);text(f.iter,R,137,25,ink,700,'right',true);
 rule(164);
 label('INDIVIDUALS',191);
 text(f.N,L,241,62,ink,700);
 text('detected',L+120,222,18,blue,600);text(f.obs,R,222,24,blue,700,'right',true);
 text('undetected',L+120,257,18,orange,600);text(f.N-f.obs,R,257,24,orange,700,'right',true);
 let mx=Math.ceil(Math.max(...F.map(k=>k.N))/10)*10, mn=Math.floor(Math.min(...F.map(k=>k.obs))/10)*10;
 const xx=j=>L+1+(R-L-1)*j/(F.length-1), yy=y=>370-(y-mn)*72/(mx-mn);
 for(let t=mn;t<=mx;t+=20){line(L,yy(t),R,yy(t),'#dbe5ec',1)}
 for(let key of ['N','obs']){
  c.beginPath();F.forEach((v,j)=>c.lineTo(xx(j),yy(v[key])));c.strokeStyle=key==='N'?'#ccd6de':'#c3dfef';c.lineWidth=1.5;c.stroke();
  c.beginPath();for(let j=0;j<=idx;j++)c.lineTo(xx(j),yy(F[j][key]));c.strokeStyle=key==='N'?ink:blue;c.lineWidth=1.9;c.stroke();
 }
 line(xx(idx),290,xx(idx),376,'#536c7e',1.2);
 for(let key of ['N','obs'])cir(xx(idx),yy(f[key]),4,key==='N'?ink:blue,'white',1);
 line(L,397,L+18,397,ink,2.6);text('Total',L+26,397,15,ink,500);
 line(L+92,397,L+110,397,blue,2.6);text('Detected',L+118,397,15,blue,500);
 text(F[0].iter+'–'+F[F.length-1].iter,R,397,15,grey,500,'right',true);
 rule(421);label('CALLS',448);text(f.ids.length,R,448,24,ink,700,'right',true);
 let bar=(R-L)*n/f.ids.length;rect(L,475,bar,7,blue);rect(L+bar+2,475,R-L-bar-2,7,orange);
 text(n+' detected',L,505,18,blue,600);text((f.ids.length-n)+' missed',R,505,18,orange,600,'right');
 const block=F.slice(idx+1-stride,idx+1);
 const ns=block.reduce((n,j)=>n+j.splits,0),nm=block.reduce((n,j)=>n+j.merges,0);
 rule(531);label('ACCEPTED MOVES',558);text(stride===1?D.attempts+' attempts':'Draws '+block[0].iter+'–'+f.iter,R,558,16,grey,500,'right');
 if(stride===1&&mark){cir(L+10,601,8,null,spl,3);cir(L+193,601,8,null,mer,3)}
 text('Splits',L+30,601,19,spl,600);text(ns,L+130,601,27,spl,700,'right',true);
 text('Merges',L+213,601,19,mer,600);text(nm,R,601,27,mer,700,'right',true);
 rule(637);label(centerMode?'CENTER VIEW':'CALL LOCATIONS',666);
 function key(y,t){text(t,L+41,y,17.5,ink,500)}
 cross(L+12,701);key(701,'Recorder');
 if(centerMode){
   cir(L+12,739,11,blue);text(8,L+12,739,13,'white',700,'center');key(739,'Detected individual');
   cir(L+12,777,11,orange);text(5,L+12,777,13,'white',700,'center');key(777,'Undetected individual');
   line(L,814,L+25,814,'#668dad',2);key(814,'Recorder to assigned center');
   text('Numbers give calls per individual.',L,851,17,grey,500);
 }else{
   cir(L+12,738,6.6,dark);key(738,'Activity center');
   cir(L+6,775,5,blue);cir(L+19,775,5,orange);key(775,'Detected and missed calls');
   line(L,812,L+25,812,'#668dad',2);key(812,'Recorder to detected call');
   c.setLineDash([2,3]);line(L,849,L+25,849,grey,1.8);c.setLineDash([]);key(849,'Call to activity center')
 }
 rule(878);
 text(chosen<0?(stride===1?'Each frame is one MCMC draw.':'One frame every '+stride+' MCMC iterations.'):'Call '+(sel+1)+'   /   '+(counts[chosen]||0)+' calls assigned to this center',L,902,16,grey,500);
 c.restore()
}
