// Cost-aware bounded LZ77 reparse and canonical dynamic Huffman coding for RFC1951.
import {deflateRawSync,inflateRawSync,inflateSync} from 'node:zlib';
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
// Adjacent code-length runs lower dynamic header cost. Try a
// count-shaped tree without altering the real histogram used to price
// payload bits. A second family admits short zero holes as virtual
// leaves; these symbols are never emitted and all true codes remain valid.
function shapedFrequency(freq,fill){
 const a=freq.slice();
 if(fill)for(let i=1;i+1<a.length;){
   if(a[i]){i++;continue;}
   let j=i;while(j<a.length&&!a[j])j++;
   if(j<a.length&&j-i<=2&&a[i-1]<=8&&a[j]<=8)for(let k=i;k<j;k++)a[k]=1;
   i=j;
 }
 for(let i=0;i<a.length;){
   if(!a[i]){i++;continue;}
   let j=i+1,min=a[i],max=a[i],sum=a[i];
   while(j<a.length&&a[j]){
     const lo=Math.min(min,a[j]),hi=Math.max(max,a[j]);
     if(hi>Math.max(lo+2,lo*1.6))break;
     min=lo;max=hi;sum+=a[j++];
   }
   if(j-i>=3){const weight=Math.max(1,Math.round(sum/(j-i)));for(let k=i;k<j;k++)a[k]=weight;}
   i=j;
 }
 return a;
}
function treePlan(lit,dist,ll,dl){
 let nl=286;while(nl>257&&!ll[nl-1])nl--;
 let nd=30;while(nd>1&&!dl[nd-1])nd--;
 const seq=rle([...ll.subarray(0,nl),...dl.subarray(0,nd)]),cf=new Uint32Array(19);
 for(const [s] of seq)cf[s]++;
 const cl=lengths(cf,7);let nc=19;while(nc>4&&!cl[CO[nc-1]])nc--;
 let bits=3+14+nc*3;
 for(const [s,,k] of seq)bits+=cl[s]+k;
 for(let i=0;i<286;i++)if(lit[i])bits+=lit[i]*(ll[i]+(i>=257?LEX[i-257]:0));
 for(let i=0;i<30;i++)if(dist[i])bits+=dist[i]*(dl[i]+DEX[i]);
 return {ll,dl,nl,nd,seq,cl,nc,bits};
}
function selectTree(lit,dist){
 const ll=lengths(lit,15),dl=lengths(dist,15);
 let best=treePlan(lit,dist,ll,dl);
 // Evaluate alternate shape only for the alphabets that have enough
 // active neighbors to benefit, not for an already homogeneous tiny tree.
 for(const fill of [false,true]){
   const l=lengths(shapedFrequency(lit,fill),15),d=lengths(shapedFrequency(dist,fill),15);
   const lChange=l.some((x,i)=>x!==ll[i]),dChange=d.some((x,i)=>x!==dl[i]);
   const candidates=[];
   if(lChange)candidates.push([l,dl]);
   if(dChange)candidates.push([ll,d]);
   if(lChange&&dChange)candidates.push([l,d]);
   for(const [x,y] of candidates){
     const p=treePlan(lit,dist,x,y);
     if(p.bits<best.bits)best=p;
   }
 }
 return best;
}
function dynamicWrite(w,tokens,final){
 const {lit,dist}=histogram(tokens),{ll,dl,nl,nd,seq,cl,nc}=selectTree(lit,dist);
 const lc=codes(ll),dc=codes(dl),cc=codes(cl);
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
// Re-estimate a few local cut positions on the ACTUAL final token stream,
// rather than on the first model's discarded tokens. No parse is rerun and
// no dictionary is reset. Strict actual bit improvement is required.
function updateH(h,l,d,sign){
 if(d){h.lit[257+LS[l]]+=sign;h.dist[DS[d]]+=sign;}else h.lit[l]+=sign;
}
function refineCuts(parts){
 if(parts.length<2)return parts;
 const states=parts.map(tokens=>{const h=histogram(tokens);return {tokens,h,cost:dynamicBits(h)};});
 function move(a,b,amount,apply=false){
   const x={lit:a.h.lit.slice(),dist:a.h.dist.slice()},y={lit:b.h.lit.slice(),dist:b.h.dist.slice()};
   if(amount<0){
     const z=a.tokens.lens.length;
     for(let i=z+amount;i<z;i++){const l=a.tokens.lens[i],d=a.tokens.dists[i];updateH(x,l,d,-1);updateH(y,l,d,1);}
   }else{
     for(let i=0;i<amount;i++){const l=b.tokens.lens[i],d=b.tokens.dists[i];updateH(x,l,d,1);updateH(y,l,d,-1);}
   }
   const c=dynamicBits(x),d=dynamicBits(y),cost=c+d;
   if(apply){
     if(amount<0){
       for(const prop of ['lens','dists'])b.tokens[prop]=a.tokens[prop].splice(a.tokens[prop].length+amount).concat(b.tokens[prop]);
     }else{
       for(const prop of ['lens','dists'])a.tokens[prop]=a.tokens[prop].concat(b.tokens[prop].splice(0,amount));
     }
     a.h=x;b.h=y;a.cost=c;b.cost=d;
   }
   return cost;
 }
 for(let i=0;i+1<states.length;i++){
   const a=states[i],b=states[i+1],na=a.tokens.lens.length,nb=b.tokens.lens.length;
   const h={lit:a.h.lit.slice(),dist:a.h.dist.slice()};
   for(let k=0;k<286;k++)h.lit[k]+=b.h.lit[k];h.lit[256]--;
   for(let k=0;k<30;k++)h.dist[k]+=b.h.dist[k];
   const merged=dynamicBits(h);
   let best=a.cost+b.cost,shift=0;
   if(merged<best){
     for(const prop of ['lens','dists'])a.tokens[prop]=a.tokens[prop].concat(b.tokens[prop]);
     a.h=h;a.cost=merged;states.splice(i+1,1);i--;continue;
   }
   // Fixed current code lengths cheaply suggest the best local shift.
   // Rebuild trees only at the best directional offsets, then accept a
   // cut shift solely on its actual dynamic bit cost. The model cannot
   // outrun the exact measured objective.
   const al=lengths(a.h.lit,15),ad=lengths(a.h.dist,15),bl=lengths(b.h.lit,15),bd=lengths(b.h.dist,15);
   function tokenPrice(l,d,lt,dt){
     if(!d)return lt[l]||15;
     return (lt[257+LS[l]]||15)+(dt[DS[d]]||15);
   }
   for(const sign of [-1,1]){
     const max=Math.min(512,Math.floor(Math.min(na,nb)/4),sign<0?na-16:nb-16);
     const from=sign<0?a.tokens:b.tokens;
     let sum=0,gain=0,off=0;
     for(let k=1;k<=max;k++){
       let ix=sign<0?na-k:k-1,l=from.lens[ix],d=from.dists[ix];
       let diff=tokenPrice(l,d,al,ad)-tokenPrice(l,d,bl,bd);
       sum-=sign*diff;
       if(sum>gain){gain=sum;off=sign*k;}
     }
     if(off){const cost=move(a,b,off);if(cost<best){best=cost;shift=off;}}
   }
   if(shift)move(a,b,shift,true);
 }
 return states.map(x=>x.tokens);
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
const WIDTH=15;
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
     if(count<14){dl[at+count]=d;ll[at+count]=l;count++;}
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
 // Exact suffix-neighbor search in selected distance-symbol windows.
 // For any interval of candidate prior positions, the lexicographic
 // predecessor or successor has the longest common prefix. Maintain
 // that interval in a hierarchical bitset indexed by suffix-array rank.
 // Select at most one class with strong observed cheaper-than-nearer
 // inversions; all existing candidates remain available.
 const hist=histogram(tokens).dist,tree=lengths(hist,15),candidates=[];
 let maxNear=0;
 for(let k=0;k<30;k++){
   const cost=(tree[k]||10)+DEX[k];
   if(hist[k]>=16&&maxNear-cost>=2) candidates.push([k,hist[k]*(maxNear-cost)]);
   if(hist[k]>=16)maxNear=Math.max(maxNear,cost);
 }
 candidates.sort((a,b)=>b[1]-a[1]||a[0]-b[0]);
 let inverse=null;
 if(candidates.length){
   const rank=arena(ws,'classRank',Int32Array,n);inverse=rank;
   for(let i=0;i<n;i++)rank[sa[i]]=i;
   const bits=[];for(let m=n;m>1;){m=Math.ceil(m/32);bits.push(new Uint32Array(m));}
   function set(pos,add){
     for(const a of bits){const word=pos>>>5,mask=1<<(pos&31),before=a[word];
       const after=add?before|mask:before&~mask;a[word]=after;
       if((before===0)===(after===0))break;pos=word;
     }
   }
   function lower(pos,lev=0){
     if(pos<0||lev>=bits.length)return -1;
     const a=bits[lev],word=pos>>>5;
     const mask=a[word]&((-1) >>> (31-(pos&31)));
     if(mask)return word*32+31-Math.clz32(mask);
     const next=lower(word-1,lev+1);return next<0?-1:next*32+31-Math.clz32(a[next]);
   }
   function upper(pos,lev=0){
     if(lev>=bits.length||pos>=bits[lev].length*32)return -1;
     const a=bits[lev],word=pos>>>5,mask=a[word]&(-1<<(pos&31));
     if(mask)return word*32+31-Math.clz32(mask&-mask);
     const next=upper(word+1,lev+1);return next<0?-1:next*32+31-Math.clz32(a[next]&-a[next]);
   }
   for(const [k] of candidates.slice(0,1)){
     for(const a of bits)a.fill(0);
     const lo=DB[k],hi=k===29?32768:DB[k+1]-1;
     for(let i=lo;i<n;i++){
       set(rank[i-lo],true);if(i>hi)set(rank[i-hi-1],false);
       if(i<offset||n-i<3||runs[i]===258&&i&&b[i]===b[i-1])continue;
       const p=i-offset,at=p*WIDTH,count=cnt[p],max=Math.min(258,n-i),r=rank[i];
       // Avoid LCP queries unless a 3-byte match is possible; all available
       // exact candidates for the class are collapsed by longest length.
       let dist=0,len=2;
       for(const j of [lower(r-1),upper(r+1)])if(j>=0){
         const x=sa[j];if(b[i]===b[x]&&b[i+1]===b[x+1]&&b[i+2]===b[x+2]){
           const l=lcp(i,x,max,3);if(l>len){len=l;dist=i-x;}
         }
       }
       if(!dist)continue;
       let slot=count;
       for(let a=0;a<count;a++)if(DS[dl[at+a]]===k){slot=a;break;}
       if(slot<count&&ll[at+slot]>=len)continue;
       dl[at+slot]=dist;ll[at+slot]=len;if(slot===count)cnt[p]++;
     }
   }
 }
 return {size,b,offset,dl,ll,cnt,sa,levels,inverse};
}
function parseCached(cache,tokens,soft,start=0,end=cache.size){
 const {b,offset,dl,ll,cnt}=cache,size=end-start;
 const h=histogram(tokens),lt=lengths(h.lit,15),dt=lengths(h.dist,15);
 const litCost=new Float32Array(256),lenCost=new Float32Array(259),disCost=new Float32Array(32769);
 const ltotal=h.lit.reduce((a,b)=>a+b,0)+143,dtotal=h.dist.reduce((a,b)=>a+b,0)+15;
 // Tight local code-cost model: once a statistically distinct block has
 // its own Huffman tree, known symbols get their actual encoded bit length.
 // A novel symbol is charged a count-derived estimated code length rather
 // than receiving the arbitrary global missing-symbol prior.
 const cost=(f,len,total,miss)=>soft===2?(f?len:Math.min(15,Math.ceil(Math.log2(total+1))+2)):
   soft?(Math.log2(total/(f+.5))*.70+(len||miss)*.30):(len||miss);
 for(let i=0;i<256;i++)litCost[i]=cost(h.lit[i],lt[i],ltotal,13);
 for(let l=3;l<=258;l++){const k=LS[l];lenCost[l]=cost(h.lit[257+k],lt[257+k],ltotal,13)+LEX[k];}
 const classCost=new Float32Array(30);for(let k=0;k<30;k++)classCost[k]=cost(h.dist[k],dt[k],dtotal,10)+DEX[k];for(let d=1;d<=32768;d++)disCost[d]=classCost[DS[d]];
 const dp=new Float32Array(size+1),selL=new Uint16Array(size),selD=new Uint16Array(size),seenLength=new Int32Array(259),seenCost=new Float32Array(259);
 for(let p=size-1;p>=0;p--){
   let best=litCost[b[p+start+offset]]+dp[p+1],bestL=1,bestD=0;
   const q=p+start,at=q*WIDTH,n=cnt[q];
   for(let a=0;a<n;a++){
     const d=dl[at+a],l=Math.min(ll[at+a],size-p),dc=disCost[d],list=CAND[l];
     if(seenLength[l]===p+1&&seenCost[l]<=dc)continue;seenLength[l]=p+1;seenCost[l]=dc;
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
// Reuse the existing suffix order only for the chosen LZ tokens. A
// fixed-length match may use a cheaper actual distance code without
// changing any decoded byte, token position, or length. This searches
// at most 32 adjacent suffixes on each side; exact prefix ranks and the
// 32KiB preceding dictionary validate every candidate.
function reassignDistanceBlocks(stream,cache,ws){
 const {sa,levels,b,offset,size}=cache;
 let rank=cache.inverse;
 if(!rank){rank=arena(ws,'classRank',Int32Array,b.length);for(let i=0;i<sa.length;i++)rank[sa[i]]=i;}
 const r=new Reader(stream),w=new Writer(stream.length+8);let final,pos=0,changed=false,budget=2*size;
 do{
   const begin=r.pos;final=r.read(1);const type=r.read(2);
   if(type===0)return stream;
   if(type!==1&&type!==2)throw Error('reserved block');
   const [l,d]=type===1?[FIXED_L,FIXED_D]:dynamic(r),costs=new Float32Array(30);costs.fill(Infinity);
   let min=Infinity;
   for(const v of d.t){const k=v>>>4,n=v&15;if(n&&k<30){const c=n+DEX[k];costs[k]=c;min=Math.min(min,c);}}
   const tokens={lens:[],dists:[]};let adjusted=false;
   for(;;){const s=r.symbol(l);if(s===256)break;
     if(s<256){tokens.lens.push(s);tokens.dists.push(0);pos++;continue;}
     const len=LB[s-257]+r.read(LEX[s-257]),k=r.symbol(d),dist=DB[k]+r.read(DEX[k]),old=costs[k];let best=old,bestD=dist;
     const lev=Math.floor(Math.log2(len)),step=1<<lev,i=offset+pos;
     if(old>min&&budget>0&&lev<levels.length&&i+len<=b.length){
       const rr=rank[i],cl=levels[lev],p1=cl[i],p2=cl[i+len-step];
       for(let side=0;side<2&&budget>0;side++)for(let j=1;j<=32&&budget>0;j++){
         const q=rr+(side?j:-j);if(q<0||q>=sa.length)break;budget--;
         const x=sa[q];if(x+len>b.length||cl[x]!==p1||cl[x+len-step]!==p2)break;
         const nd=i-x;if(nd<1||nd>32768)continue;const c=costs[DS[nd]];
         if(c<best||(c===best&&best<old&&nd<bestD)){best=c;bestD=nd;}
       }
     }
     if(bestD!==dist)adjusted=true;
     tokens.lens.push(len);tokens.dists.push(bestD);pos+=len;
   }
   const bitEnd=r.pos,oldBits=bitEnd-begin;
   if(adjusted){const h=histogram(tokens),bits=selectTree(h.lit,h.dist).bits;
     if(bits<oldBits){const before=w.pos;dynamicWrite(w,tokens,final);if(w.pos-before!==bits)throw Error('distance recode bit cost');changed=true;continue;}
   }
   w.write(final?1:0,1);w.write(type,2);w.append(stream,begin+3,bitEnd);
 }while(!final);
 if(pos!==size)throw Error('distance recode raw size');
 return changed?w.result():stream;
}
// After the adjacent-rank pass, test the block's own recurring concrete
// displacements on its selected tokens. Equal prefixes need not be near
// one another in suffix order. A fixed top-eight shortlist (frequency ×
// code-cost advantage) and exact rank equality give cheap direct probes.
function reassignRecurringDistances(stream,cache){
 const {levels,b,offset,size}=cache,r=new Reader(stream),w=new Writer(stream.length+8);let final,pos=0,changed=false,budget=2*size;
 do{
   const begin=r.pos,start=pos;final=r.read(1);const type=r.read(2);
   if(type===0)return stream;
   if(type!==1&&type!==2)throw Error('reserved block');
   const [l,d]=type===1?[FIXED_L,FIXED_D]:dynamic(r),costs=new Float32Array(30);costs.fill(Infinity);
   let max=0,min=Infinity;
   for(const v of d.t){const k=v>>>4,n=v&15;if(n&&k<30){const c=n+DEX[k];costs[k]=c;min=Math.min(min,c);max=Math.max(max,c);}}
   const tokens={lens:[],dists:[]},freq=new Map();
   for(;;){const s=r.symbol(l);if(s===256)break;
     if(s<256){tokens.lens.push(s);tokens.dists.push(0);pos++;continue;}
     const len=LB[s-257]+r.read(LEX[s-257]),k=r.symbol(d),dist=DB[k]+r.read(DEX[k]);
     tokens.lens.push(len);tokens.dists.push(dist);pos+=len;freq.set(dist,(freq.get(dist)||0)+1);
   }
   const hints=[];
   for(const [dist,count] of freq){const score=count*Math.max(1,max-costs[DS[dist]]);let j=hints.length;
     while(j>0&&(score>hints[j-1][1]||score===hints[j-1][1]&&dist<hints[j-1][0]))j--;
     if(j<8){hints.splice(j,0,[dist,score]);if(hints.length>8)hints.pop();}
   }
   let p=start,adjusted=false;
   for(let t=0;t<tokens.lens.length;t++){
     const len=tokens.lens[t],dist=tokens.dists[t];if(!dist){p++;continue;}
     const i=offset+p,lev=Math.floor(Math.log2(len)),step=1<<lev;let best=costs[DS[dist]],bestD=dist;
     if(best>min&&lev<levels.length&&i+len<=b.length&&budget>0){
       const cl=levels[lev],p1=cl[i],p2=cl[i+len-step];
       for(const [nd] of hints){if(budget<=0)break;const cost=costs[DS[nd]];if(nd>i||cost>=best)continue;budget--;
         const j=i-nd;if(cl[j]===p1&&cl[j+len-step]===p2){best=cost;bestD=nd;}
       }
     }
     if(bestD!==dist){tokens.dists[t]=bestD;adjusted=true;}p+=len;
   }
   if(p!==pos)throw Error('distance hint raw size');
   const bitEnd=r.pos;
   if(adjusted){const h=histogram(tokens),bits=selectTree(h.lit,h.dist).bits;
     if(bits<bitEnd-begin){const before=w.pos;dynamicWrite(w,tokens,final);if(w.pos-before!==bits)throw Error('distance hint bit cost');changed=true;continue;}
   }
   w.write(final?1:0,1);w.write(type,2);w.append(stream,begin+3,bitEnd);
 }while(!final);
 if(pos!==size)throw Error('distance hint workspace size');return changed?w.result():stream;
}
// A parse workspace is a memory bound, not a DEFLATE dictionary boundary.
// Recode only profitable pairs across its artificial block cut. The exact
// literal/length/distance sequence is unchanged; no match is rewritten.
// Scan compressed output using bounded histograms, then materialize tokens
// only for a chosen merged span of at most two raw workspaces.
function mergeWorkspaceBoundaries(stream,block){
 const r=new Reader(stream),original=[],parts=[];let final,pos=0;
 do{
   const begin=r.pos,start=pos;final=r.read(1);const type=r.read(2);
   // Stored blocks require absolute byte alignment; retain the already
   // valid original stream instead of recoding a mixed stored stream.
   if(type===0)return stream;
   if(type!==1&&type!==2)throw Error('reserved block');
   const [l,d]=type===1?[FIXED_L,FIXED_D]:dynamic(r),lit=new Uint32Array(286),dist=new Uint32Array(30);
   for(;;){const s=r.symbol(l);if(s>285)throw Error('length');lit[s]++;
     if(s===256)break;if(s<256){pos++;continue;}
     pos+=LB[s-257]+r.read(LEX[s-257]);const k=r.symbol(d);if(k>29)throw Error('distance');dist[k]++;r.pos+=DEX[k];
   }
   if(r.pos>stream.length*8)throw Error('short block');
   const first=original.length,last=first,end=pos,bitEnd=r.pos,bits=bitEnd-begin;
   const item={first,last,begin,bitEnd,start,end,type,lit,dist,bits};original.push(item);parts.push(item);
 }while(!final);
 let merged=false;
 for(let i=0;i+1<parts.length;i++){
   const a=parts[i],b=parts[i+1];
   if(a.end%block!==0||b.end-a.start>2*block)continue;
   const lit=a.lit.map((v,k)=>v+b.lit[k]),dist=a.dist.map((v,k)=>v+b.dist[k]);lit[256]--;
   const bits=selectTree(lit,dist).bits;if(bits>=a.bits+b.bits)continue;
   parts[i]={first:a.first,last:b.last,start:a.start,end:b.end,type:2,lit,dist,bits};parts.splice(i+1,1);merged=true;i--;
 }
 if(!merged)return stream;
 const w=new Writer(stream.length+8);
 for(let i=0;i<parts.length;i++){
   const a=parts[i],last=i===parts.length-1;
   if(a.first===a.last){
     // For Huffman blocks only, payload bits are independent of absolute
     // bit offset. Preserve all untouched trees/tokens, changing BFINAL only.
     w.write(last?1:0,1);w.write(a.type,2);w.append(stream,a.begin+3,a.bitEnd);continue;
   }
   const tokens={lens:[],dists:[]};
   for(let j=a.first;j<=a.last;j++){
     const b=original[j];r.pos=b.begin+3;
     const [l,d]=b.type===1?[FIXED_L,FIXED_D]:dynamic(r);
     for(;;){const s=r.symbol(l);if(s===256)break;
       if(s<256){tokens.lens.push(s);tokens.dists.push(0);continue;}
       const n=LB[s-257]+r.read(LEX[s-257]),k=r.symbol(d),dist=DB[k]+r.read(DEX[k]);tokens.lens.push(n);tokens.dists.push(dist);
     }
     if(r.pos!==b.bitEnd)throw Error('block boundary');
   }
   const before=w.pos;dynamicWrite(w,tokens,last);if(w.pos-before!==a.bits)throw Error('merged bit cost');
 }
 return w.result();
}
export function optimize(raw,block=262144,reparseEnabled=true){
 const w=new Writer(raw.length*2+65536),workspace={};let altW=null,hintW=null;
 let thirdBudget=Math.floor(raw.length*.50),localCodeBudget=Math.floor(raw.length*.10);
 for(let start=0;start<raw.length;start+=block){
   const end=Math.min(raw.length,start+block),finish=end===raw.length;
   const native=deflateRawSync(raw.subarray(start,end),{level:9,memLevel:8,dictionary:raw.subarray(Math.max(0,start-32768),start)});
   const tokens=parseTokens(native);
   const a=new Writer((end-start)*2+4096);dynamicWrite(a,tokens,true);
   const b=new Writer((end-start)*2+4096),c=new Writer((end-start)*2+4096);
   let cache=null;
   if(reparseEnabled){
     cache=cacheMatches(raw,start,end,tokens,workspace);
     const t1=parseCached(cache,tokens,false),cuts=findCuts(t1);dynamicWriteSplit(b,t1,true,cuts);
     // Refine costs separately for statistically distinct Huffman blocks.
     // Match cache edges can still refer to any earlier bytes; only their
     // ending is clamped to the current block boundary.
     let prevToken=0,prevRaw=0,finalParts=[];
     for(let k=0;k<cuts.length;k++){
       const endToken=cuts[k],part={lens:t1.lens.slice(prevToken,endToken),dists:t1.dists.slice(prevToken,endToken)};
       let endRaw=prevRaw;
       for(let i=0;i<part.lens.length;i++)endRaw+=part.dists[i]?part.lens[i]:1;
       const t2=parseCached(cache,part,true,prevRaw,endRaw);
       let chosen=t2;const n=endRaw-prevRaw,oldBits=dynamicBits(histogram(part)),bits=dynamicBits(histogram(t2));
       // Another model iteration only where the first local model materially
       // changed actual cost; raw positions have a deterministic whole-image cap.
       if(n<=thirdBudget&&bits+Math.max(128,oldBits*.01)<oldBits){
         thirdBudget-=n;const t3=parseCached(cache,t2,true,prevRaw,endRaw);
         if(dynamicBits(histogram(t3))<bits)chosen=t3;
       }
       // Keep the complete V13 selection available. A budgeted local code
       // pass can enter only as a smaller actual dynamic block, independent
       // of its estimated objective. Work is bounded by raw positions.
       if(n<=localCodeBudget&&part.lens.length>=60&&bits<=oldBits){
         localCodeBudget-=n;
         const candidate=parseCached(cache,chosen,2,prevRaw,endRaw);
         if(dynamicBits(histogram(candidate))<dynamicBits(histogram(chosen)))chosen=candidate;
       }
       finalParts.push(chosen);
       prevToken=endToken;prevRaw=endRaw;
     }
     const relaxed=refineCuts(finalParts);
     for(let k=0;k<relaxed.length;k++)dynamicWrite(c,relaxed[k],k===relaxed.length-1);
   }
   // Append the smallest bit-exact stream block, native fallback included.
   let best=native;if(a.result().length<best.length)best=a.result();if(reparseEnabled&&b.result().length<best.length)best=b.result();if(reparseEnabled&&c.result().length<best.length)best=c.result();
   let alternate=best;
   if(cache)try{
     const trial=reassignDistanceBlocks(best,cache,workspace);
     if(trial.length<best.length&&inflateRawSync(trial,{dictionary:raw.subarray(Math.max(0,start-32768),start)}).equals(raw.subarray(start,end)))alternate=trial;
   }catch{}
   let hinted=alternate;
   if(cache)try{
     const trial=reassignRecurringDistances(alternate,cache);
     if(trial.length<alternate.length&&inflateRawSync(trial,{dictionary:raw.subarray(Math.max(0,start-32768),start)}).equals(raw.subarray(start,end)))hinted=trial;
   }catch{}
   // Preserve both previous whole paths (including their eventual merges).
   // Materialize a third path lazily only when the recurring hints improve.
   if(alternate!==best&&!altW){altW=new Writer(raw.length*2+65536);altW.append(w.result(),0,w.pos);}
   if(hinted!==alternate&&!hintW){const prefix=altW||w;hintW=new Writer(raw.length*2+65536);hintW.append(prefix.result(),0,prefix.pos);}
   appendBlocks(w,best,finish);
   if(altW)appendBlocks(altW,alternate,finish);
   if(hintW)appendBlocks(hintW,hinted,finish);
 }
 const tail=Buffer.alloc(4);tail.writeUInt32BE(adler(raw));
 const header=Buffer.from([0x78,0xda]);
 function finishStream(stream){
   try{
     const merged=mergeWorkspaceBoundaries(stream,block);
     if(merged.length<stream.length){const trial=Buffer.concat([header,merged,tail]);if(inflateSync(trial).equals(raw))return trial;}
   }catch{}
   const packed=Buffer.concat([header,stream,tail]);
   if(!inflateSync(packed).equals(raw))throw Error('invalid optimal parse');return packed;
 }
 let packed=finishStream(w.result());
 if(altW)try{const alternate=finishStream(altW.result());if(alternate.length<packed.length)packed=alternate;}catch{}
 if(hintW)try{const hinted=finishStream(hintW.result());if(hinted.length<packed.length)packed=hinted;}catch{}
 return packed;
}
