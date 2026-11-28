// Combine independent raw RFC 1951 DEFLATE blocks, seeded with previous bytes.
// Only standard LZ77 references to bytes already produced are retained.
import {deflateRawSync, constants as Z} from 'node:zlib';
const LEX=[0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0];
const DEX=[0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,13];
const CO=[16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15];
function rev(n,k){let r=0;for(let i=0;i<k;i++){r=(r<<1)|(n&1);n>>>=1;}return r;}
function table(lens){
 let m=0;const counts=new Uint16Array(16),next=new Uint16Array(16);
 for(const n of lens){if(n)counts[n]++;if(n>m)m=n;}
 if(!m)return {m:1,t:new Uint16Array(2)};
 for(let n=1;n<=15;n++)next[n]=(next[n-1]+counts[n-1])<<1;
 const t=new Uint16Array(1<<m);
 for(let s=0;s<lens.length;s++){
   const n=lens[s];if(!n)continue;const r=rev(next[n]++,n);
   for(let at=r;at<t.length;at+=1<<n)t[at]=(s<<4)|n;
 }
 return {m,t};
}
const FIXED_L=table(Array.from({length:288},(_,i)=>i<144?8:i<256?9:i<280?7:8));
const FIXED_D=table(Array(32).fill(5));
class Reader{
 constructor(b){this.b=b;this.pos=0;}
 peek(n){const p=this.pos>>>3,s=this.pos&7,b=this.b;return (((b[p]||0)|((b[p+1]||0)<<8)|((b[p+2]||0)<<16))>>>s)&((1<<n)-1);}
 read(n){const c=this.peek(n);this.pos+=n;return c;}
 symbol(ht){const v=ht.t[this.peek(ht.m)],n=v&15;if(!n)throw Error('Huffman code');this.pos+=n;return v>>>4;}
}
function dynamic(r){
 const nl=r.read(5)+257,nd=r.read(5)+1,nc=r.read(4)+4;
 const clen=new Uint8Array(19);for(let j=0;j<nc;j++)clen[CO[j]]=r.read(3);
 const ch=table(clen),lens=[];
 while(lens.length<nl+nd){
   let s=r.symbol(ch);
   if(s<16)lens.push(s);
   else{
     const n=s===16?r.read(2)+3:s===17?r.read(3)+3:r.read(7)+11;
     const val=s===16?lens[lens.length-1]:0;
     for(let i=0;i<n;i++)lens.push(val);
   }
 }
 if(lens.length!==nl+nd)throw Error('code count');
 return [table(lens.slice(0,nl)),table(lens.slice(nl))];
}
class Writer{
 constructor(size){this.b=Buffer.alloc(size);this.pos=0;}
 write(v,n){
   let i=this.pos>>>3,off=this.pos&7;
   while(n>0){const k=Math.min(n,8-off);this.b[i++]|=(v&((1<<k)-1))<<off;v>>>=k;n-=k;off=0;this.pos+=k;}
 }
 append(source,begin,end){
   const r=new Reader(source);r.pos=begin;
   while(r.pos+8<=end)this.write(r.read(8),8);
   if(r.pos<end){let n=end-r.pos;this.write(r.read(n),n);}
 }
 align(){this.pos=(this.pos+7)&~7;}
 result(){return this.b.subarray(0,(this.pos+7)>>>3);}
}
function appendBlocks(w,stream,lastChunk){
 const r=new Reader(stream);let final;
 do{
   final=r.read(1);const t=r.read(2),start=r.pos;
   w.write(final&&lastChunk?1:0,1);w.write(t,2);
   if(t===0){
     r.pos=(r.pos+7)&~7;const s=r.pos;const n=r.read(16),c=r.read(16);
     if((n^c)!==65535)throw Error('stored block');
     r.pos+=n*8;w.align();w.append(stream,s,r.pos);
   }else if(t===1||t===2){
     const [l,d]=t===1?[FIXED_L,FIXED_D]:dynamic(r);
     while(true){
       const s=r.symbol(l);if(s===256)break;if(s<256)continue;
       if(s>285)throw Error('length');
       r.pos+=LEX[s-257];const ds=r.symbol(d);if(ds>29)throw Error('distance');r.pos+=DEX[ds];
     }
     w.append(stream,start,r.pos);
   }else throw Error('reserved block');
   if(r.pos>stream.length*8)throw Error('short stream');
 }while(!final);
}
function adler(b){
 let a=1,s=0;
 for(let k=0;k<b.length;){const end=Math.min(b.length,k+5552);for(;k<end;k++){a+=b[k];s+=a;}a%=65521;s%=65521;}
 return ((s<<16)|a)>>>0;
}
export function segmented(raw,block,level,memLevel,strategy=Z.Z_DEFAULT_STRATEGY){
 const w=new Writer(raw.length*2+4096); 
 for(let start=0;start<raw.length;start+=block){
   const end=Math.min(raw.length,start+block);
   const stream=deflateRawSync(raw.subarray(start,end),{level,memLevel,strategy,dictionary:raw.subarray(Math.max(0,start-32768),start)});
   appendBlocks(w,stream,end===raw.length);
 }
 const tail=Buffer.alloc(4);tail.writeUInt32BE(adler(raw));
 return Buffer.concat([Buffer.from([0x78,0xda]),w.result(),tail]);
}
export { Writer, Reader, dynamic, FIXED_L, FIXED_D, LEX, DEX, CO, rev, adler, appendBlocks };
