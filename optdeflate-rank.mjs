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
 const leaves=id.slice(),merged=[];
 for(const k of leaves)if(!weights[k])weights[k]=1;
 leaves.sort((a,b)=>weights[a]-weights[b]||a-b);
 let lp=0,mp=0,next=n;
 function take(){
   if(lp>=leaves.length)return merged[mp++];
   if(mp>=merged.length)return leaves[lp++];
   const a=leaves[lp],b=merged[mp];
   if(weights[a]<weights[b]||weights[a]===weights[b]&&a<b){lp++;return a;}
   mp++;return b;
 }
 let remaining=leaves.length;
 while(remaining>1){
   const a=take(),b=take(),node=next++;
   parent[a]=parent[b]=node;weights[node]=weights[a]+weights[b];merged.push(node);remaining--;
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
 const n=tokens.lens.length;if(n<180)return [n];
 const set=new Set([0,n]);
 for(let k=1;k<24;k++)set.add(Math.floor(n*k/24));
 let bytes=0;for(let i=0;i<n;i++)bytes+=tokens.dists[i]?tokens.lens[i]:1;
 let at=0,step=Math.max(4096,Math.floor(bytes/24)),target=step;
 for(let i=0;i<n-1;i++){
   at+=tokens.dists[i]?tokens.lens[i]:1;
   if(at>=target){set.add(i+1);while(target<=at)target+=step;}
 }
 const points=[...set].sort((a,b)=>a-b),m=points.length,H=316,pref=new Uint32Array(m*H),hist=new Uint32Array(H);
 let p=0;
 for(let j=0;j<m;j++){
   while(p<points[j]){
     const d=tokens.dists[p],l=tokens.lens[p];
     if(!d)hist[l]++;else{hist[257+LS[l]]++;hist[286+DS[d]]++;}p++;
   }
   pref.set(hist,j*H);
 }
 const memo=new Float64Array(m*m);
 function cost(a,b){
   const key=a*m+b,c=memo[key];if(c)return c;
   const lit=new Uint32Array(286),dist=new Uint32Array(30),x=a*H,y=b*H;
   for(let i=0;i<286;i++)lit[i]=pref[y+i]-pref[x+i];
   lit[256]=1;
   for(let i=0;i<30;i++)dist[i]=pref[y+286+i]-pref[x+286+i];
   const v=dynamicBits({lit,dist});memo[key]=v;return v;
 }
 const cuts=[];
 function split(a,b,depth){
   if(!depth||points[b]-points[a]<180){cuts.push(points[b]);return;}
   let best=cost(a,b)-24,cut=-1;
   for(let k=a+1;k<b;k++){
     if(points[k]-points[a]<60||points[b]-points[k]<60)continue;
     const v=cost(a,k)+cost(k,b);if(v<best){best=v;cut=k;}
   }
   if(cut<0)cuts.push(points[b]);else{split(a,cut,depth-1);split(cut,b,depth-1);}
 }
 split(0,m-1,4);return cuts;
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
const WIDTH=14;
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
// Suffix order and compact LCP interval tree. The last visited occurrence
// in an interval gives the nearest previous source for every branching
// prefix length, rather than only a fixed list of sampled lengths.
function suffixOrder(bytes,ws){
 const n=bytes.length,sa=arena(ws,"sa",Int32Array,n),list=arena(ws,"sort",Int32Array,n),counts=arena(ws,"counts",Int32Array,Math.max(n+1,257),true);
 let rank=arena(ws,"sRank0",Int32Array,n),classes=256;
 for(let i=0;i<n;i++){rank[i]=bytes[i]+1;counts[rank[i]]++;}
 let sum=0;for(let r=0;r<=classes;r++){const c=counts[r];counts[r]=sum;sum+=c;}
 for(let i=0;i<n;i++)sa[counts[rank[i]]++]=i;
 const levels=[rank];let level=1;
 for(let step=1;step<512&&step<n;step*=2){
   let p=0;for(let i=Math.max(0,n-step);i<n;i++)list[p++]=i;
   for(let j=0;j<n;j++)if(sa[j]>=step)list[p++]=sa[j]-step;
   counts.fill(0,0,classes+1);
   for(let i=0;i<n;i++)counts[rank[list[i]]]++;
   let at=0;for(let r=0;r<=classes;r++){const c=counts[r];counts[r]=at;at+=c;}
   for(let i=0;i<n;i++){const v=list[i];sa[counts[rank[v]]++]=v;}
   const next=arena(ws,"sRank"+level++,Int32Array,n);let c=0,lastA=-1,lastB=-1;
   for(let i=0;i<n;i++){
     const v=sa[i],a=rank[v],b=v+step<n?rank[v+step]:0;
     if(a!==lastA||b!==lastB){c++;lastA=a;lastB=b;}next[v]=c;
   }
   rank=next;classes=c;if(step*2<=256)levels.push(rank);
   if(classes===n)break;
 }
 return {sa,levels};
}
function cacheMatches(raw,start,end,tokens,ws){
 const size=end-start,base=Math.max(0,start-32768),n=end-base,b=raw.subarray(base,end),offset=start-base;
 const known=arena(ws,"known",Uint16Array,size,true),remain=arena(ws,"remain",Uint16Array,size,true);
 for(let k=0,p=0;k<tokens.lens.length;k++){
   const d=tokens.dists[k],l=tokens.lens[k];if(!d){p++;continue;}
   for(let i=0;i<l;i++){known[p+i]=d;remain[p+i]=l-i;}p+=l;
 }
 const {sa,levels}=suffixOrder(b,ws);
 function lcp(i,j,max,initial=0){
   let l=Math.min(max,initial);
   for(let k=levels.length-1;k>=0;k--){
     const step=1<<k;if(l+step<=max&&levels[k][i+l]===levels[k][j+l])l+=step;
   }
   return l;
 }
 const parent=arena(ws,"parent",Int32Array,2*n+1),depth=arena(ws,"depth",Uint16Array,2*n+1),last=arena(ws,"last",Int32Array,2*n+1,true);
 const root=n,stack=new Int32Array(260);stack[0]=root;parent[root]=-1;depth[root]=0;
 let top=0,nextNode=n+1;parent[sa[0]]=root;
 for(let k=1;k<n;k++){
   const i=sa[k-1],j=sa[k],bound=Math.min(258,n-Math.max(i,j));
   const len=b[i]===b[j]?lcp(i,j,bound):0;
   let child=i;
   while(top>0&&depth[stack[top]]>len)child=stack[top--];
   if(depth[stack[top]]<len){
     const node=nextNode++;depth[node]=len;parent[node]=stack[top];parent[child]=node;stack[++top]=node;
   }
   parent[j]=stack[top];
 }
 const runs=arena(ws,"runs",Uint16Array,n+1);runs[n]=0;
 for(let i=n-1;i>=0;i--)runs[i]=b[i]===b[i+1]?Math.min(258,runs[i+1]+1):1;
 const dl=arena(ws,"dl",Uint16Array,size*WIDTH),ll=arena(ws,"ll",Uint16Array,size*WIDTH),cnt=arena(ws,"cnt",Uint8Array,size,true);
 for(let i=0;i<n;i++){
   const p=i-offset,max=Math.min(258,n-i),at=p*WIDTH;
   const pure=max===258&&runs[i]===258&&i&&b[i]===b[i-1];
   if(p>=0&&pure&&(i&7)!==0){dl[at]=1;ll[at]=258;cnt[p]=1;continue;}
   let count=0;
   function add(d,l){
     if(p<0||d<1||d>32768||l<3)return;
     const cls=DS[d];
     for(let k=0;k<count;k++){
       if(dl[at+k]===d||DS[dl[at+k]]===cls){
         if(l>ll[at+k]){dl[at+k]=d;ll[at+k]=l;}return;
       }
     }
     if(count<WIDTH){dl[at+count]=d;ll[at+count]=l;count++;}
   }
   if(p>=0&&max>=3){
     const d=known[p];if(d)add(d,lcp(i,i-d,max,remain[p]));
     if(i&&b[i]===b[i-1]&&runs[i]>=3)add(1,Math.min(max,runs[i]));
   }
   let prev=-1,node=parent[i],steps=0;
   // Branching-prefix traversal has a deterministic cap; sparse pure-run
   // updates preserve the exact maximal distance-one candidate.
   while(node>=0&&depth[node]>=3&&steps++<32){
     const j=last[node]-1;last[node]=i+1;
     if(j>=0&&i-j<=32768&&j!==prev){add(i-j,Math.min(depth[node],max));prev=j;}
     node=parent[node];
   }
   if(p>=0)cnt[p]=count;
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
