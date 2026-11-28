import {optimize} from './optdeflate.mjs';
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
   const keys=[...colors.keys()];
   // Different reversible index orders can improve the filtered index stream.
   const alphaRank=k=>(k&255)===255?256:(k&255);
   const lum=k=>299*(k>>>24)+587*((k>>>16)&255)+114*((k>>>8)&255);
   const orders=[keys,keys.slice().sort((a,b)=>a-b),keys.slice().sort((a,b)=>alphaRank(a)-alphaRank(b)||colors.get(b)-colors.get(a)||a-b),keys.slice().sort((a,b)=>alphaRank(a)-alphaRank(b)||lum(a)-lum(b)||a-b)];
   for(const order of orders){
     const map=new Map(order.map((k,i)=>[k,i])),pixels=new Uint8Array(count),plte=Buffer.alloc(3*order.length),alpha=Buffer.alloc(order.length);
     let lastAlpha=-1;
     for(let i=0;i<order.length;i++){
       const k=order[i];plte[3*i]=k>>>24;plte[3*i+1]=k>>>16;plte[3*i+2]=k>>>8;alpha[i]=k&255;if(alpha[i]!==255)lastAlpha=i;
     }
     for(let p=0,i=0;i<rgba.length;i+=4,p++)pixels[p]=map.get(((rgba[i]<<24)|(rgba[i+1]<<16)|(rgba[i+2]<<8)|rgba[i+3])>>>0);
     modes.push({type:3,bpp:1,pixels,plte,trns:lastAlpha<0?null:alpha.subarray(0,lastAlpha+1)});
   }
 }
 return modes;
}
function filterBank(mode,w,h){
 const {bpp,pixels}=mode,stride=w*bpp,rowSize=stride+1,bank=Array.from({length:5},()=>Buffer.alloc(rowSize*h));
 const criteria=[[],[],[],[],[]];const pairs=new Uint32Array(5*65536);let stamp=0;const lut=Float64Array.from({length:stride+1},(_,n)=>n?n*Math.log2(n):0);
 for(let y=0;y<h;y++){
   const at=y*stride,off=y*rowSize,sa=[0,0,0,0,0],nz=[0,0,0,0,0],runs=[0,0,0,0,0],freq=Array.from({length:5},()=>new Uint16Array(256)),last=[-1,-1,-1,-1,-1],np=[0,0,0,0,0];stamp++;
   for(let t=0;t<5;t++)bank[t][off]=t;
   for(let x=0;x<stride;x++){
     const v=pixels[at+x],a=x>=bpp?pixels[at+x-bpp]:0,b=y?pixels[at+x-stride]:0,c=y&&x>=bpp?pixels[at+x-stride-bpp]:0,idx=off+x+1;
     bank[0][idx]=v;bank[1][idx]=v-a;bank[2][idx]=v-b;bank[3][idx]=v-((a+b)>>>1);bank[4][idx]=v-paeth(a,b,c);
     for(let t=0;t<5;t++){const k=bank[t][idx];sa[t]+=signed(k);nz[t]+=k!==0;freq[t][k]++;runs[t]+=k!==last[t];if(last[t]>=0){const pair=(t<<16)|(last[t]<<8)|k;if(pairs[pair]!==stamp){np[t]++;pairs[pair]=stamp;}}last[t]=k;}
   }
   let e=Array(5).fill(0);
   for(let t=0;t<5;t++)for(let k=0;k<256;k++)e[t]-=lut[freq[t][k]];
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
function buildDictionary(bank,rows,context=8192){
 const raw=Buffer.allocUnsafe(rows*bank.rowSize);
 for(let y=0;y<rows;y++){
   const at=y*bank.rowSize;
   const dict=raw.subarray(Math.max(0,at-context),at);
   let best=Infinity,chosen=null;
   for(let t=0;t<5;t++){
     const r=bank.bank[t].subarray(at,at+bank.rowSize);
     const n=deflateSync(r,{level:2,memLevel:5,dictionary:dict}).length;
     if(n<best){chosen=r;best=n;}
   }
   raw.set(chosen,at);
 }
 return raw;
}
export function encode(input){
 const {width:w,height:h,rgba}=decode(input);
 let best=input,bestRaw=null,bestMode=null;
 const trials=[];
 for(const mode of colorModes(rgba,w,h)){
   const bank=filterBank(mode,w,h);
   const candidates=[...bank.bank,...[0,1,2,3,4].map(m=>buildAdaptive(bank,h,m,0)),buildAdaptive(bank,h,0,32),buildAdaptive(bank,h,4,8)];
   for(const raw of candidates){
     const stream=deflateSync(raw,{level:6,memLevel:8});
     const png=pack(w,h,mode,stream);if(png.length<best.length){best=png;bestRaw=raw;bestMode=mode;}
     trials.push({mode,raw,size:png.length});
   }
 }
 trials.sort((a,b)=>a.size-b.size);
 if(trials[0].size>trials[0].raw.length*.92)return best; // incompressible data; retain exact fallback
 const mode=trials[0].mode;
 const bank=filterBank(mode,w,h);
 const dict=buildDictionary(bank,h);
 const dstream=deflateSync(dict,{level:6,memLevel:8});
 const dpng=pack(w,h,mode,dstream);if(dpng.length<best.length){best=dpng;bestRaw=dict;bestMode=mode;}
 trials.push({mode,raw:dict,size:dpng.length});
 trials.sort((a,b)=>a.size-b.size);
 for(const {mode,raw} of trials.slice(0,3)){
   for(const [strategy,memLevel] of [[z.Z_DEFAULT_STRATEGY,8],[z.Z_DEFAULT_STRATEGY,9],[z.Z_FILTERED,8]]){
     const stream=deflateSync(raw,{level:9,memLevel,strategy});
     const png=pack(w,h,mode,stream);if(png.length<best.length){best=png;bestRaw=raw;bestMode=mode;}
   }
 }
 if(bestRaw&&best.length<bestRaw.length*.80){
   try{
     const stream=optimize(bestRaw,262144,true);
     const png=pack(w,h,bestMode,stream);
     if(png.length<best.length)best=png;
   }catch{
     // A valid, exact native-zlib encoding already exists. Never jeopardize it.
   }
 }
 return best;
}
