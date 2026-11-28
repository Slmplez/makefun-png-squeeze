// Cost-aware bounded LZ77 reparse and canonical dynamic Huffman coding for RFC1951.
import {deflateRawSync,inflateSync} from 'node:zlib';
import {Writer,Reader,dynamic,FIXED_L,FIXED_D,LEX,DEX,CO,rev,adler,appendBlocks} from './deflate.mjs';
const LB=[3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258];
const DB=[1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577];
const LS=new Uint8Array(259),DS=new Uint8Array(32769);
for(let n=3,k=0;n<=258;n++){while(k+1<LB.length&&n>=LB[k+1])k++;LS[n]=k;}
for(let n=1,k=0;n<=32768;n++){while(k+1<DB.length&&n>=DB[k+1])k++;DS[n]=k;}
function parseTokens(buf){
 const r=new Reader(buf),lens=[],dists=[];
 let final;
 do{
   final=r.read(1);let typ=r.read(2);
   if(typ===0){
     r.pos=(r.pos+7)&~7;const n=r.read(16);r.read(16);
     for(let i=0;i<n;i++){lens.push(r.read(8));dists.push(0);}
   }else{
     const [l,d]=typ===1?[FIXED_L,FIXED_D]:dynamic(r);
     for(;;){const sym=r.symbol(l);if(sym===256)break;
       if(sym<256){lens.push(sym);dists.push(0);}
       else{const si=sym-257,n=LB[si]+r.read(LEX[si]),di=r.symbol(d),dd=DB[di]+r.read(DEX[di]);lens.push(n);dists.push(dd);}
     }
   }
 }while(!final);
 return {lens,dists};
}
function histogram(tokens){
 const lit=new Uint32Array(286),dist=new Uint32Array(30);
 lit[256]=1;
 for(let i=0;i<tokens.lens.length;i++){let d=tokens.dists[i],l=tokens.lens[i];if(!d)lit[l]++;else{lit[257+LS[l]]++;dist[DS[d]]++;}}
 return {lit,dist};
}
function lengths(freq,limit){
 const n=freq.length,id=[];for(let i=0;i<n;i++)if(freq[i])id.push(i);
 if(!id.length)id.push(0);
 if(id.length===1)id.push(id[0]===0?1:0);
 const weights=Array.from(freq),parent=new Int32Array(2*n+1);parent.fill(-1);
 const q=id.slice();for(const k of q)if(!weights[k])weights[k]=1;
 let next=n;
 // Tiny alphabets; simple min scans avoid heap allocation complexity.
 while(q.length>1){
   let p=0;for(let k=1;k<q.length;k++)if(weights[q[k]]<weights[q[p]]||weights[q[k]]===weights[q[p]]&&q[k]<q[p])p=k;
   const a=q[p];q[p]=q[q.length-1];q.pop();
   p=0;for(let k=1;k<q.length;k++)if(weights[q[k]]<weights[q[p]]||weights[q[k]]===weights[q[p]]&&q[k]<q[p])p=k;
   const b=q[p];q[p]=next;weights[next]=weights[a]+weights[b];parent[a]=parent[b]=next++;
 }
 const cnt=new Int32Array(limit+1);let overflow=0;
 for(const k of id){let l=0,p=k;while(parent[p]>=0){p=parent[p];l++;}if(l>limit){l=limit;overflow++;}cnt[l]++;}
 // Rebalance clipped tree to restore the Kraft equality.
 let kraft=0;for(let l=1;l<=limit;l++)kraft+=cnt[l]<<(limit-l);
 while(kraft>(1<<limit)){
   let l=limit-1;while(l>0&&!cnt[l])l--;if(!l||!cnt[limit])throw Error('length limit');
   cnt[l]--;cnt[l+1]+=2;cnt[limit]--;kraft--;
 }
 if(kraft!==(1<<limit))throw Error('non-complete Huffman tree');
 id.sort((a,b)=>weights[a]-weights[b]||a-b);
 const out=new Uint8Array(n);let k=0;
 for(let l=limit;l>0;l--)for(let c=0;c<cnt[l];c++)out[id[k++]]=l;
 return out;
}
function codes(lens){
 const cnt=new Uint16Array(16),next=new Uint16Array(16),out=new Uint16Array(lens.length);
 for(const l of lens)if(l)cnt[l]++;
 for(let l=1;l<16;l++)next[l]=(next[l-1]+cnt[l-1])<<1;
 for(let i=0;i<lens.length;i++)if(lens[i])out[i]=rev(next[lens[i]]++,lens[i]);return out;
}
function rle(lens){
 const seq=[];
 for(let i=0;i<lens.length;){const t=lens[i];let end=i+1;while(end<lens.length&&lens[end]===t)end++;
   let n=end-i;if(t===0){
     while(n>=11){let m=Math.min(138,n);seq.push([18,m-11,7]);n-=m;}
     if(n>=3){let m=Math.min(10,n);seq.push([17,m-3,3]);n-=m;}
     while(n--)seq.push([0,0,0]);
   }else{
     seq.push([t,0,0]);n--;
     while(n>=3){let m=Math.min(6,n);seq.push([16,m-3,2]);n-=m;}
     while(n--)seq.push([t,0,0]);
   }
   i=end;
 }
 return seq;
}
function dynamicWrite(w,tokens,final){
 const {lit,dist}=histogram(tokens),ll=lengths(lit,15),dl=lengths(dist,15),lc=codes(ll),dc=codes(dl);
 let nl=286;while(nl>257&&!ll[nl-1])nl--;let nd=30;while(nd>1&&!dl[nd-1])nd--;
 const seq=rle([...ll.subarray(0,nl),...dl.subarray(0,nd)]),cf=new Uint32Array(19);
 for(const [s]of seq)cf[s]++;
 const cl=lengths(cf,7),cc=codes(cl);let nc=19;while(nc>4&&!cl[CO[nc-1]])nc--;
 w.write(final?1:0,1);w.write(2,2);w.write(nl-257,5);w.write(nd-1,5);w.write(nc-4,4);
 for(let i=0;i<nc;i++)w.write(cl[CO[i]],3);
 for(const [s,b,k]of seq){w.write(cc[s],cl[s]);if(k)w.write(b,k);}
 for(let i=0;i<tokens.lens.length;i++){
   const x=tokens.lens[i],d=tokens.dists[i];
   if(!d)w.write(lc[x],ll[x]);
   else{
     let s=LS[x];w.write(lc[257+s],ll[257+s]);w.write(x-LB[s],LEX[s]);
     s=DS[d];w.write(dc[s],dl[s]);w.write(d-DB[s],DEX[s]);
   }
 }
 w.write(lc[256],ll[256]);
}
function rangeH(tokens,start,end){
 const lit=new Uint32Array(286),dist=new Uint32Array(30);lit[256]=1;
 for(let i=start;i<end;i++){const d=tokens.dists[i],l=tokens.lens[i];if(!d)lit[l]++;else{lit[257+LS[l]]++;dist[DS[d]]++;}}
 return {lit,dist};
}
function dynamicBits(h){
 const {lit,dist}=h,ll=lengths(lit,15),dl=lengths(dist,15);
 let nl=286;while(nl>257&&!ll[nl-1])nl--;let nd=30;while(nd>1&&!dl[nd-1])nd--;
 const seq=rle([...ll.subarray(0,nl),...dl.subarray(0,nd)]),cf=new Uint32Array(19);
 for(const [s]of seq)cf[s]++;
 const cl=lengths(cf,7);let nc=19;while(nc>4&&!cl[CO[nc-1]])nc--;
 let bits=3+14+nc*3;
 for(const [x,,k]of seq)bits+=cl[x]+k;
 for(let i=0;i<286;i++)if(lit[i])bits+=lit[i]*(ll[i]+(i>=257?LEX[i-257]:0));
 for(let i=0;i<30;i++)if(dist[i])bits+=dist[i]*(dl[i]+DEX[i]);
 return bits;
}
function findCuts(tokens){
 const cuts=[];
 function split(start,end,depth){
   const size=end-start;
   if(depth===0||size<180){cuts.push(end);return;}
   const whole=dynamicBits(rangeH(tokens,start,end));
   let best=whole-48,cut=0;
   const options=new Set();
   for(const ratio of [.2,.35,.5,.65,.8])options.add(start+Math.floor(size*ratio));
   // Candidate boundaries in uncompressed byte space as well as token space.
   let bytes=0;for(let i=start;i<end;i++)bytes+=tokens.dists[i]?tokens.lens[i]:1;
   let sofar=0,target=bytes*.25,step=target;
   for(let i=start;i<end-1;i++){
     sofar+=tokens.dists[i]?tokens.lens[i]:1;
     if(sofar>=target){if(i+1-start>=60&&end-(i+1)>=60)options.add(i+1);target+=step;if(target>=bytes)break;}
   }
   for(const m of options){if(m-start<60||end-m<60)continue;
     const score=dynamicBits(rangeH(tokens,start,m))+dynamicBits(rangeH(tokens,m,end));
     if(score<best){best=score;cut=m;}
   }
   if(cut){split(start,cut,depth-1);split(cut,end,depth-1);}
   else cuts.push(end);
 }
 split(0,tokens.lens.length,2);return cuts;
}
function dynamicWriteSplit(w,tokens,final,cuts=findCuts(tokens)){
 let start=0;
 for(let k=0;k<cuts.length;k++){
   const end=cuts[k],part={lens:tokens.lens.slice(start,end),dists:tokens.dists.slice(start,end)};
   dynamicWrite(w,part,final&&k===cuts.length-1);start=end;
 }
}
// Match cache is independent of coding costs: both DP passes reuse exactly the
// same valid candidate edges. Longer-prefix chains avoid wasting work on
// abundant short matches. All matching and parsing loops have fixed caps.
const WIDTH=10;
const CAND=Array.from({length:259},(_,l)=>{
  const out=new Set();function add(k){if(k>=3&&k<=l)out.add(k);}
  add(l);add(l-1);add(l-2);
  if(l>8){
    const q=LS[l];
    for(let j=Math.max(0,q-4);j<=q;j++){add(LB[j]);if(j+1<LB.length)add(LB[j+1]-1);}
    for(const x of [10,18,34,66,130,257])add(x);
  }else for(let k=3;k<l-2;k++)add(k);
  return Uint16Array.from(out);
});
// Reuse bounded block workspaces instead of retaining a succession of
// external typed-array buffers until a later garbage collection.
function arena(ws,key,Type,length,clear=false){
 let a=ws[key];
 if(!a||a.length<length)a=ws[key]=new Type(length);
 const out=a.length===length?a:a.subarray(0,length);
 if(clear)out.fill(0);
 return out;
}
// Build exact equality classes of 1,2,4,...,256-byte prefixes by
// collision-resolved pair interning. Lexicographic sorting is unnecessary
// for the nearest-prefix match candidates.
function prefixClasses(bytes,workspace){
 const n=bytes.length,levels=[],sizes=[];
 let rank=arena(workspace,"rank0",Uint32Array,n),classes=256;
 for(let i=0;i<n;i++)rank[i]=bytes[i]+1;
 levels.push(rank);sizes.push(classes);
 let cap=1;while(cap<2*n+1)cap*=2;
 const keyA=arena(workspace,"keyA",Uint32Array,cap),keyB=arena(workspace,"keyB",Uint32Array,cap),values=arena(workspace,"values",Uint32Array,cap),mask=cap-1;
 for(let step=1;step<256&&step<n;step*=2){
   values.fill(0);
   const out=arena(workspace,"rank"+levels.length,Uint32Array,n);let c=0,probeBudget=n*4;
   for(let i=0;i<n;i++){
     const a=rank[i],b=i+step<n?rank[i+step]:0;
     let h=(Math.imul(a,0x9e3779b1)^Math.imul(b,0x85ebca6b))&mask;
     while(values[h]&&(keyA[h]!==a||keyB[h]!==b)){
       if(--probeBudget<0)throw Error('prefix-class insertion work cap');
       h=(h+1)&mask;
     }
     if(!values[h]){keyA[h]=a;keyB[h]=b;values[h]=++c;}
     out[i]=values[h];
   }
   rank=out;classes=c;levels.push(rank);sizes.push(c);
   if(c===n)break;
 }
 return {levels,sizes};
}
function cacheMatches(raw,start,end,tokens,workspace){
 const size=end-start,base=Math.max(0,start-32768),n=end-base,b=raw.subarray(base,end),offset=start-base;
 const known=arena(workspace,"known",Uint16Array,size,true),remain=arena(workspace,"remain",Uint16Array,size,true);
 for(let k=0,p=0;k<tokens.lens.length;k++){
   const d=tokens.dists[k],l=tokens.lens[k];if(!d){p++;continue;}
   for(let i=0;i<l;i++){known[p+i]=d;remain[p+i]=l-i;}p+=l;
 }
 const {levels,sizes}=prefixClasses(b,workspace);
 function lcp(i,j,max,initial=0){
   let l=Math.min(max,initial);
   for(let k=levels.length-1;k>=0;k--){
     const step=1<<k;
     if(l+step<=max&&levels[k][i+l]===levels[k][j+l])l+=step;
   }
   // If ranks became unique early there is no longer match. A 256-byte
   // maximum rank can be combined with its next 1- or 2-byte ranks.
   return l;
 }
 // For each useful prefix length, retain its nearest previous source.
 // Power-of-two lengths use exact classes; intermediate lengths use the
 // overlapping prefix/suffix class pair and explicitly verify collisions.
 const schedule=[3,4,6,8,12,16,24,32,48,64,96,128,160,192,224,240,256,258];
 const descriptors=schedule.filter(len=>len<=n).map(len=>{
   const k=Math.min(levels.length-1,31-Math.clz32(len)),step=1<<k;
   return {len,k,step,table:arena(workspace,"table"+len,Int32Array,len===step?sizes[k]+1:1<<17,true)};
 }).filter(q=>q.len<=q.step*2);
 const dl=arena(workspace,"dl",Uint16Array,size*WIDTH),ll=arena(workspace,"ll",Uint16Array,size*WIDTH),cnt=arena(workspace,"cnt",Uint8Array,size,true);
 const hits=new Int32Array(descriptors.length),hitLengths=new Uint16Array(descriptors.length);
 const runs=arena(workspace,"runs",Uint16Array,n+1);runs[n]=0;for(let i=n-1;i>=0;i--)runs[i]=b[i]===b[i+1]?Math.min(258,runs[i+1]+1):1;
 for(let i=0;i<n;i++){
   const p=i-offset,max=Math.min(258,n-i),at=p*WIDTH;
   if(p>=0&&max===258&&runs[i]===258&&i&&b[i]===b[i-1]&&(i&7)!==0){dl[at]=1;ll[at]=258;cnt[p]=1;continue;}
   let hn=0,prior=-2;
   for(const q of descriptors){
     if(i+q.len>n)break;
     const ar=levels[q.k],a=ar[i];
     let j;
     if(q.len===q.step){j=q.table[a]-1;q.table[a]=i+1;}
     else{
       const z=ar[i+q.len-q.step],slot=(Math.imul(a,0x9e3779b1)^Math.imul(z,0x85ebca6b))>>>15;
       j=q.table[slot]-1;q.table[slot]=i+1;
       if(j>=0&&(ar[j]!==a||ar[j+q.len-q.step]!==z))j=-1;
     }
     if(p>=0&&j>=0&&i-j<=32768){
       if(j===prior){hitLengths[hn-1]=q.len;}
       else{hits[hn]=j;hitLengths[hn++]=q.len;prior=j;}
     }
   }
   if(p<0||max<3)continue;
   let count=0;
   function add(d,l){
     if(d<1||d>32768||l<3)return;
     const cls=DS[d];
     for(let k=0;k<count;k++){
       if(dl[at+k]===d||DS[dl[at+k]]===cls){
         if(l>ll[at+k]){dl[at+k]=d;ll[at+k]=l;}
         return;
       }
     }
     if(count<WIDTH){dl[at+count]=d;ll[at+count]=l;count++;}
   }
   const d=known[p];if(d)add(d,lcp(i,i-d,max,remain[p]));
   if(i&&b[i]===b[i-1]&&b[i+1]===b[i]&&b[i+2]===b[i]){
     const l=lcp(i,i-1,max,3);add(1,l);if(l===max){cnt[p]=count;continue;}
   }
   for(let k=hn-1;k>=0;k--){
     const j=hits[k],hint=hitLengths[k],dist=i-j;
     let seen=false;for(let q=0;q<count;q++)if(dl[at+q]===dist){seen=true;break;}
     if(!seen)add(dist,lcp(i,j,max,hint));
   }
   cnt[p]=count;
 }
 return {size,b,offset,dl,ll,cnt};
}
function parseCached(cache,tokens,soft,start=0,end=cache.size){
 const {b,offset,dl,ll,cnt}=cache,size=end-start;
 const h=histogram(tokens),lt=lengths(h.lit,15),dt=lengths(h.dist,15);
 const litCost=new Float32Array(256),lenCost=new Float32Array(259),disCost=new Float32Array(32769);
 const ltotal=h.lit.reduce((a,b)=>a+b,0)+143,dtotal=h.dist.reduce((a,b)=>a+b,0)+15;
 const cost=(f,len,total,miss)=>soft?(Math.log2(total/(f+.5))*.70+(len||miss)*.30):(len||miss);
 for(let i=0;i<256;i++)litCost[i]=cost(h.lit[i],lt[i],ltotal,13);
 for(let l=3;l<=258;l++){const k=LS[l];lenCost[l]=cost(h.lit[257+k],lt[257+k],ltotal,13)+LEX[k];}
 for(let d=1;d<=32768;d++){const k=DS[d];disCost[d]=cost(h.dist[k],dt[k],dtotal,10)+DEX[k];}
 const dp=new Float32Array(size+1),selL=new Uint16Array(size),selD=new Uint16Array(size);
 for(let p=size-1;p>=0;p--){
   let best=litCost[b[p+start+offset]]+dp[p+1],bestL=1,bestD=0;
   const q=p+start,at=q*WIDTH,n=cnt[q];
   for(let a=0;a<n;a++){
     const d=dl[at+a],l=Math.min(ll[at+a],size-p),dc=disCost[d],list=CAND[l];
     for(let j=0;j<list.length;j++){
       const k=list[j],v=dc+lenCost[k]+dp[p+k];
       if(v<best){best=v;bestL=k;bestD=d;}
     }
   }
   dp[p]=best;selL[p]=bestL;selD[p]=bestD;
 }
 const lens=[],dists=[];
 for(let p=0;p<size;){const l=selL[p],d=selD[p];lens.push(d?l:b[p+start+offset]);dists.push(d);p+=l;}
 return {lens,dists};
}
export function optimize(raw,block=262144,reparseEnabled=true){
 const w=new Writer(raw.length*2+65536),workspace={};
 for(let start=0;start<raw.length;start+=block){
   const end=Math.min(raw.length,start+block),finish=end===raw.length;
   const native=deflateRawSync(raw.subarray(start,end),{level:9,memLevel:8,dictionary:raw.subarray(Math.max(0,start-32768),start)});
   const tokens=parseTokens(native);
   const a=new Writer((end-start)*2+4096);dynamicWrite(a,tokens,true);
   const b=new Writer((end-start)*2+4096),c=new Writer((end-start)*2+4096);
   if(reparseEnabled){
     const cache=cacheMatches(raw,start,end,tokens,workspace);
     const t1=parseCached(cache,tokens,false),cuts=findCuts(t1);dynamicWriteSplit(b,t1,true,cuts);
     // Refine costs separately for statistically distinct Huffman blocks.
     // Match cache edges can still refer to any earlier bytes; only their
     // ending is clamped to the current block boundary.
     let prevToken=0,prevRaw=0;
     for(let k=0;k<cuts.length;k++){
       const endToken=cuts[k],part={lens:t1.lens.slice(prevToken,endToken),dists:t1.dists.slice(prevToken,endToken)};
       let endRaw=prevRaw;
       for(let i=0;i<part.lens.length;i++)endRaw+=part.dists[i]?part.lens[i]:1;
       const t2=parseCached(cache,part,true,prevRaw,endRaw);
       dynamicWrite(c,t2,k===cuts.length-1);
       prevToken=endToken;prevRaw=endRaw;
     }
   }
   // Append the smallest bit-exact stream block, native fallback included.
   let best=native;if(a.result().length<best.length)best=a.result();if(reparseEnabled&&b.result().length<best.length)best=b.result();if(reparseEnabled&&c.result().length<best.length)best=c.result();
   appendBlocks(w,best,finish);
 }
 const tail=Buffer.alloc(4);tail.writeUInt32BE(adler(raw));
 const packed=Buffer.concat([Buffer.from([0x78,0xda]),w.result(),tail]);
 if(!inflateSync(packed).equals(raw))throw Error('invalid optimal parse');
 return packed;
}
