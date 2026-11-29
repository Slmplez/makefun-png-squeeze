import {optimize} from './optdeflate.mjs';
import {optimize as optimizeRank} from './optdeflate-rank.mjs';
// Standalone lossless RGBA8 PNG recompression; standard PNG filters, zlib stream.
import {deflateSync,inflateSync,constants as z} from 'node:zlib';
const SIG=Buffer.from([137,80,78,71,13,10,26,10]);
const crcTable=Uint32Array.from({length:256},(_,v)=>{for(let k=0;k<8;k++)v=v&1?(v>>>1)^0xedb88320:v>>>1;return v>>>0;});
function chunk(t,data){
 const b=Buffer.allocUnsafe(12+data.length);b.writeUInt32BE(data.length);b.write(t,4,'ascii');b.set(data,8);
 let crc=0xffffffff;for(let i=4;i<b.length-4;i++)crc=(crc>>>8)^crcTable[(crc^b[i])&255];
 b.writeUInt32BE((~crc)>>>0,b.length-4);return b;
}
function paeth(a,b,c){
 const pa=Math.abs(b-c),pb=Math.abs(a-c),pc=Math.abs(a+b-2*c);return pa<=pb&&pa<=pc?a:pb<=pc?b:c;
}
function decode(input){
 if(!input.subarray(0,8).equals(SIG))throw Error('Invalid PNG');
 let width=0,height=0,parts=[];
 for(let i=8;i+12<=input.length;){
   const n=input.readUInt32BE(i),t=input.toString('ascii',i+4,i+8),p=i+8;
   if(p+n+4>input.length)throw Error('truncated');
   if(t==='IHDR'){
     width=input.readUInt32BE(p);height=input.readUInt32BE(p+4);
     if(input[p+8]!==8||input[p+9]!==6||input[p+10]||input[p+11]||input[p+12])throw Error('expected RGBA8');
   }
   else if(t==='IDAT')parts.push(input.subarray(p,p+n));
   else if(t==='IEND')break;
   i=p+n+4;
 }
 const row=width*4,raw=inflateSync(Buffer.concat(parts),{maxOutputLength:(row+1)*height});
 if(raw.length!==(row+1)*height)throw Error('size');
 const rgba=new Uint8Array(row*height);
 for(let y=0;y<height;y++){
   const at=y*(row+1),dst=y*row,t=raw[at];
   if(t===0){rgba.set(raw.subarray(at+1,at+1+row),dst);continue;}
   if(t>4)throw Error('filter');
   for(let x=0;x<row;x++){
     const a=x>=4?rgba[dst+x-4]:0,b=y?rgba[dst+x-row]:0,c=y&&x>=4?rgba[dst+x-row-4]:0;
     rgba[dst+x]=raw[at+1+x]+(t===1?a:t===2?b:t===3?(a+b)>>>1:paeth(a,b,c));
   }
 }
 return {width,height,rgba};
}
const signed=v=>Math.min(v,256-v);
function colorModes(rgba,width,height){
 const count=width*height;let opaque=true,gray=true,alphaBinary=true,trans=-1,oneTrans=true,colors=new Map();
 for(let i=0;i<rgba.length;i+=4){
   const r=rgba[i],g=rgba[i+1],b=rgba[i+2],a=rgba[i+3],rgb=(r<<16)|(g<<8)|b,key=((rgb<<8)|a)>>>0;
   if(a!==255){opaque=false;if(a!==0)alphaBinary=false;else if(trans<0)trans=rgb;else if(trans!==rgb)oneTrans=false;}
   if(r!==g||g!==b)gray=false;
   if(colors){colors.set(key,(colors.get(key)||0)+1);if(colors.size>256)colors=null;}
 }
 let canTrns=alphaBinary&&oneTrans&&trans>=0;
 if(canTrns)for(let i=0;i<rgba.length;i+=4)if(rgba[i+3]===255&&((rgba[i]<<16)|(rgba[i+1]<<8)|rgba[i+2])===trans){canTrns=false;break;}
 const modes=[];
 function direct(type,bpp,trns){
   const pixels=new Uint8Array(count*bpp);
   for(let i=0,j=0;i<rgba.length;i+=4){
     pixels[j++]=rgba[i];
     if(type===2||type===6){pixels[j++]=rgba[i+1];pixels[j++]=rgba[i+2];}
     if(type===4||type===6)pixels[j++]=rgba[i+3];
   }
   modes.push({type,bpp,pixels,trns});
 }
 if(gray){
   if(opaque||canTrns)direct(0,1,opaque?null:Buffer.from([0,trans&255]));
   else direct(4,2,null);
 }else if(opaque||canTrns)direct(2,3,opaque?null:Buffer.from([0,(trans>>>16)&255,0,(trans>>>8)&255,0,trans&255]));
 else modes.push({type:6,bpp:4,pixels:rgba});
 if(colors){
   if(!gray)modes.length=0;
   const keys=[...colors.keys()],n=keys.length,ids=new Map(keys.map((k,i)=>[k,i]));
   const initial=new Uint8Array(count),graph=new Uint32Array(n*n),degree=new Uint32Array(n);
   for(let p=0,i=0;i<rgba.length;i+=4,p++){
     const k=ids.get(((rgba[i]<<24)|(rgba[i+1]<<16)|(rgba[i+2]<<8)|rgba[i+3])>>>0);initial[p]=k;
     if(p%width){const j=initial[p-1];if(j!==k){graph[j*n+k]++;graph[k*n+j]++;degree[j]++;degree[k]++;}}
     if(p>=width){const j=initial[p-width];if(j!==k){graph[j*n+k]++;graph[k*n+j]++;degree[j]++;degree[k]++;}}
   }
   // Greedy weighted linear arrangement of the transition graph. A compact
   // arrangement encourages recurring small SUB residuals and low-entropy
   // neighboring index differences; it is still an exact palette permutation.
   const vertices=Array.from({length:n},(_,i)=>i).sort((a,b)=>degree[b]-degree[a]||colors.get(keys[b])-colors.get(keys[a])||a-b);
   const path=[];
   for(const v of vertices){
     const m=path.length,cuts=new Float64Array(m+2);
     for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){const w=graph[path[i]*n+path[j]];cuts[i+1]+=w;cuts[j+1]-=w;}
     let best=Infinity,bestAt=0,cross=0;
     for(let at=0;at<=m;at++){
       cross+=cuts[at];let cost=cross;
       for(let i=0;i<m;i++)cost+=graph[v*n+path[i]]*(i<at?at-i:i+1-at);
       if(cost<best){best=cost;bestAt=at;}
     }
     path.splice(bestAt,0,v);
   }
   const alphaRank=k=>(k&255)===255?256:(k&255);
   const lum=k=>299*(k>>>24)+587*((k>>>16)&255)+114*((k>>>8)&255);
   const orders=[keys,keys.slice().sort((a,b)=>a-b),keys.slice().sort((a,b)=>alphaRank(a)-alphaRank(b)||colors.get(b)-colors.get(a)||a-b),keys.slice().sort((a,b)=>alphaRank(a)-alphaRank(b)||lum(a)-lum(b)||a-b),path.map(i=>keys[i])];
   const seen=new Set();
   for(const order of orders){
     const key=order.join(',');if(seen.has(key))continue;seen.add(key);
     const remap=new Uint8Array(n),pixels=new Uint8Array(count),plte=Buffer.alloc(3*n),alpha=Buffer.alloc(n);
     let lastAlpha=-1;
     for(let i=0;i<n;i++){
       const k=order[i];remap[ids.get(k)]=i;plte[3*i]=k>>>24;plte[3*i+1]=k>>>16;plte[3*i+2]=k>>>8;alpha[i]=k&255;if(alpha[i]!==255)lastAlpha=i;
     }
     for(let p=0;p<count;p++)pixels[p]=remap[initial[p]];
     modes.push({type:3,bpp:1,pixels,plte,trns:lastAlpha<0?null:alpha.subarray(0,lastAlpha+1)});
   }
 }
 return modes;
}
const ABS=Uint16Array.from({length:256},(_,v)=>Math.min(v,256-v));
function filterBank(mode,w,h){
 const {bpp,pixels}=mode,stride=w*bpp,rowSize=stride+1,bank=Array.from({length:5},()=>Buffer.alloc(rowSize*h));
 const [b0,b1,b2,b3,b4]=bank,criteria=[[],[],[],[],[]];
 const hit=new Uint32Array(65536),freq=new Uint16Array(256);let stamp=0;
 const lut=Float64Array.from({length:stride+1},(_,n)=>n?n*Math.log2(n):0);
 for(let y=0;y<h;y++){
   const at=y*stride,off=y*rowSize;
   b0[off]=0;b1[off]=1;b2[off]=2;b3[off]=3;b4[off]=4;
   for(let x=0;x<stride;x++){
     const v=pixels[at+x],a=x>=bpp?pixels[at+x-bpp]:0,b=y?pixels[at+x-stride]:0,c=y&&x>=bpp?pixels[at+x-stride-bpp]:0,idx=off+x+1;
     b0[idx]=v;b1[idx]=v-a;b2[idx]=v-b;b3[idx]=v-((a+b)>>>1);b4[idx]=v-paeth(a,b,c);
   }
   const sa=[],nz=[],runs=[],e=[],np=[];
   for(let t=0;t<5;t++){
     const x=bank[t];freq.fill(0);stamp++;
     let sum=0,no=0,run=0,pairs=0,last=-1;
     const end=off+rowSize;
     for(let j=off+1;j<end;j++){
       const k=x[j];sum+=ABS[k];no+=(k!==0);freq[k]++;
       if(k!==last)run++;
       if(last>=0){const p=(last<<8)|k;if(hit[p]!==stamp){hit[p]=stamp;pairs++;}}
       last=k;
     }
     let f=0;for(let k=0;k<256;k++)f-=lut[freq[k]];
     sa.push(sum);nz.push(no);runs.push(run);e.push(f);np.push(pairs);
   }
   criteria[0].push(sa);criteria[1].push(e);criteria[2].push(nz);criteria[3].push(runs);criteria[4].push(np);
 }
 return {bank,criteria,rowSize};
}
function buildAdaptive(bank,rows,metric,penalty){
 const raw=Buffer.allocUnsafe(rows*bank.rowSize);let last=0;
 for(let y=0;y<rows;y++){
   const costs=bank.criteria[metric][y];let t=0,score=Infinity;
   for(let k=0;k<5;k++){const v=costs[k]+(k===last?0:penalty);if(v<score){score=v;t=k;}}
   bank.bank[t].copy(raw,y*bank.rowSize,y*bank.rowSize,(y+1)*bank.rowSize);last=t;
 }
 return raw;
}
function pack(w,h,mode,stream){
 const hdr=Buffer.alloc(13);hdr.writeUInt32BE(w);hdr.writeUInt32BE(h,4);hdr[8]=8;hdr[9]=mode.type;
 return Buffer.concat([SIG,chunk('IHDR',hdr),...(mode.plte?[chunk('PLTE',mode.plte)]:[]),...(mode.trns?[chunk('tRNS',mode.trns)]:[]),chunk('IDAT',stream),chunk('IEND',Buffer.alloc(0))]);
}
function buildDictionary(bank,rows,context=8192,level=2,memLevel=5){
 const raw=Buffer.allocUnsafe(rows*bank.rowSize);
 for(let y=0;y<rows;y++){
   const at=y*bank.rowSize;
   const dict=raw.subarray(Math.max(0,at-context),at);
   let best=Infinity,chosen=null;
   for(let t=0;t<5;t++){
     const r=bank.bank[t].subarray(at,at+bank.rowSize);
     const n=deflateSync(r,{level,memLevel,dictionary:dict}).length;
     if(n<best){chosen=r;best=n;}
   }
   raw.set(chosen,at);
 }
 return raw;
}
function buildBlockDictionary(bank,rows,group=16){
 const raw=Buffer.allocUnsafe(rows*bank.rowSize);
 const forms=[...bank.bank,...[0,1,4].map(m=>buildAdaptive(bank,rows,m,0))];
 for(let y=0;y<rows;y+=group){
   const at=y*bank.rowSize,end=Math.min(rows,y+group)*bank.rowSize;
   const dictionary=raw.subarray(Math.max(0,at-32768),at);
   let best=Infinity,chosen=null;
   for(const form of forms){
     const data=form.subarray(at,end),n=deflateSync(data,{level:4,memLevel:8,dictionary}).length;
     if(n<best){best=n;chosen=data;}
   }
   raw.set(chosen,at);
 }
 return raw;
}
// Five-state scanline Viterbi: each row's inverse filter depends only on
// the previous original samples, so every sequence considered is lossless.
// Rank transitions by cheap rolling 4-byte phrase overlap and exact aligned
// repetition; the complete native zlib stream decides whether to keep it.
function buildViterbi(bank,rows){
 const rs=bank.rowSize,n=rs-1,samples=Math.floor(n/4);
 const bloom=()=>Array.from({length:5},()=>[new Uint32Array(1024),new Uint32Array(1024)]);
 let prev=bloom(),curr=bloom();
 const scores=[new Float64Array(5),new Float64Array(5)],next=[new Float64Array(5),new Float64Array(5)];
 const tracks=[new Uint8Array(rows*5),new Uint8Array(rows*5)],weights=[.45,.82];
 const word=(b,i)=>(b[i]|b[i+1]<<8|b[i+2]<<16|b[i+3]<<24)>>>0;
 const hash=v=>Math.imul(v^v>>>16,0x9e3779b1)>>>0;
 for(let y=0;y<rows;y++){
   const at=y*rs+1,end=at+n;
   const local=new Float64Array(5),over=new Float64Array(25);
   for(let t=0;t<5;t++){
     const buf=bank.bank[t],a=curr[t][0],b=curr[t][1];a.fill(0);b.fill(0);
     for(let i=at;i+3<end;i+=2){
       const h=hash(word(buf,i)),x=h&32767,z=(h>>>15)&32767;
       a[x>>>5]|=1<<(x&31);b[z>>>5]|=1<<(z&31);
     }
     const entropy=n*Math.log2(n)+bank.criteria[1][y][t];
     local[t]=Math.max(7,entropy*.057+bank.criteria[4][y][t]*.65+bank.criteria[3][y][t]*.028);
     if(y){
       const hit=new Uint32Array(5),aligned=new Uint32Array(5);
       for(let i=at;i+3<end;i+=4){
         const v=word(buf,i),h=hash(v),x=h&32767,z=(h>>>15)&32767;
         const xm=1<<(x&31),zm=1<<(z&31);
         for(let p=0;p<5;p++){
           if((prev[p][0][x>>>5]&xm)&&(prev[p][1][z>>>5]&zm))hit[p]++;
           if(word(bank.bank[p],i-rs)===v)aligned[p]++;
         }
       }
       for(let p=0;p<5;p++)over[t*5+p]=(.6*hit[p]+.4*aligned[p])/Math.max(1,samples);
     }
   }
   for(let k=0;k<2;k++){
     for(let t=0;t<5;t++){
       if(!y){next[k][t]=local[t];continue;}
       let best=Infinity,bestP=0;
       for(let p=0;p<5;p++){
         const cost=scores[k][p]+local[t]*(1-weights[k]*over[t*5+p])+(p===t?0:1.5);
         if(cost<best){best=cost;bestP=p;}
       }
       next[k][t]=best;tracks[k][y*5+t]=bestP;
     }
     scores[k].set(next[k]);
   }
   const temp=prev;prev=curr;curr=temp;
 }
 const results=[];
 for(let k=0;k<2;k++){
   let t=0;for(let p=1;p<5;p++)if(scores[k][p]<scores[k][t])t=p;
   const raw=Buffer.allocUnsafe(rows*rs);
   for(let y=rows-1;y>=0;y--){
     bank.bank[t].copy(raw,y*rs,y*rs,(y+1)*rs);
     t=tracks[k][y*5+t];
   }
   results.push(raw);
 }
 return results;
}
function overhead(mode){return 57+(mode.plte?12+mode.plte.length:0)+(mode.trns?12+mode.trns.length:0);}
function filterKey(raw,step){
 let key='';for(let i=0;i<raw.length;i+=step)key+=String.fromCharCode(raw[i]);return key;
}
export function encode(input){
 const {width:w,height:h,rgba}=decode(input);
 let bestSize=input.length,bestStream=null,bestRaw=null,bestMode=null,bestBank=null;
 const trials=[];
 function keep(mode,raw,stream,bank=null){
   const size=overhead(mode)+stream.length;
   if(size<bestSize){bestSize=size;bestStream=stream;bestMode=mode;bestRaw=raw;if(bank)bestBank=bank;}
   return size;
 }
 function record(mode,raw,stream,bank){
   const size=keep(mode,raw,stream,bank);
   trials.push({mode,raw,size});trials.sort((a,b)=>a.size-b.size);
   if(trials.length>3)trials.pop();
 }
 // Fast screen of every candidate, then full higher-effort re-ranking
 // of the shortlist and each color-mode champion. This limits expensive
 // hash-chain searches on heavily repeated but noisy input.
 const finalists=[],champions=[];
 for(const mode of colorModes(rgba,w,h)){
   const bank=filterBank(mode,w,h),seen=new Set();
   let champion=null;
   const candidates=[...bank.bank,...[0,1,2,3,4].map(m=>buildAdaptive(bank,h,m,0)),buildAdaptive(bank,h,0,32),buildAdaptive(bank,h,4,8)];
   for(const raw of candidates){
     const key=filterKey(raw,bank.rowSize);if(seen.has(key))continue;seen.add(key);
     const stream=deflateSync(raw,{level:4,memLevel:8}),size=keep(mode,raw,stream,bank),item={mode,raw,bank,size};
     finalists.push(item);finalists.sort((a,b)=>a.size-b.size);if(finalists.length>5)finalists.pop();
     if(!champion||size<champion.size)champion=item;
   }
   if(champion)champions.push(champion);
 }
 for(const candidate of new Set([...finalists,...champions])){
   const {mode,raw,bank}=candidate;
   record(mode,raw,deflateSync(raw,{level:6,memLevel:8}),bank);
 }
 if(!bestStream||trials[0].size>trials[0].raw.length*.92)return bestStream?pack(w,h,bestMode,bestStream):input;
 const mode=trials[0].mode,bank=champions.find(x=>x.mode===mode).bank;
 // Two independently chosen row-filter sequences: fast local and a colder,
 // larger dictionary. Filter selection uses deterministic bounded work.
 for(const [ctx,l,mem] of [[32768,3,7]]){
   const dict=buildDictionary(bank,h,ctx,l,mem);
   const stream=deflateSync(dict,{level:6,memLevel:8});record(mode,dict,stream,bank);
 }
 for(const raw of buildViterbi(bank,h))record(mode,raw,deflateSync(raw,{level:6,memLevel:8}),bank);
 const block=buildBlockDictionary(bank,h);
 record(mode,block,deflateSync(block,{level:6,memLevel:8}),bank);
  const ratio=bestSize/bestRaw.length;
 for(let k=0;k<Math.min(ratio>.085?1:2,trials.length);k++){
   const {mode,raw}=trials[k];
   for(const [level,strategy,memLevel] of k===0?(ratio>.085?[[7,z.Z_DEFAULT_STRATEGY,8]]:[[8,z.Z_DEFAULT_STRATEGY,8],[9,z.Z_DEFAULT_STRATEGY,9]]):[[8,z.Z_DEFAULT_STRATEGY,8]]){
     const stream=deflateSync(raw,{level,memLevel,strategy});keep(mode,raw,stream);
   }
 }
 if(bestRaw&&bestSize<bestRaw.length*.80){
   const originalMode=bestMode,originalRaw=bestRaw;
   // Fast level-4 shortlist may underrank an all-None indexed stream:
   // reassess this already-available filter bank at the final native level.
   // Only low-entropy, bounded-size palettes with an actually mixed selected
   // filter path are eligible. At most one extra rank parse is permitted,
   // and both original and alternate complete streams remain eligible.
   let alternate=null;
   if(originalMode.type===3&&originalRaw.length<=1048576&&bestSize/originalRaw.length<.075){
     const bank=champions.find(x=>x.mode===originalMode)?.bank;
     if(bank){let mixed=false;const t=originalRaw[0];
       for(let p=bank.rowSize;p<originalRaw.length;p+=bank.rowSize)if(originalRaw[p]!==t){mixed=true;break;}
       if(mixed){
         const none=bank.bank[0],native=deflateSync(none,{level:9,memLevel:8});
         if(overhead(originalMode)+native.length<bestSize)alternate={raw:none,native};
       }
     }
   }
   try{
     const ratio=bestSize/originalRaw.length;
     const strategy=ratio<.075||(originalMode.type===0&&ratio<.18)?optimizeRank:optimize;
     const stream=strategy(originalRaw,262144,true);
     keep(originalMode,originalRaw,stream);
   }catch{
     // The selected native stream remains exact and valid.
   }
   if(alternate){
     keep(originalMode,alternate.raw,alternate.native);
     try{keep(originalMode,alternate.raw,optimizeRank(alternate.raw,262144,true));}catch{}
   }
 }
 return bestStream?pack(w,h,bestMode,bestStream):input;
}
