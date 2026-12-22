'use strict';
/* ================= CORE (no DOM) ================= */

function mulberry32(a){return function(){a|=0;a=a+0x6D2B79F5|0;let t=Math.imul(a^a>>>15,1|a);t=t+Math.imul(t^t>>>7,61|t)^t;return((t^t>>>14)>>>0)/4294967296;};}

/* ---------- weld + orient + normalize ---------- */
function weldSoup(soup){
  const nc=soup.length/3, F0=nc/3;
  let minx=Infinity,miny=Infinity,minz=Infinity,maxx=-Infinity,maxy=-Infinity,maxz=-Infinity;
  for(let i=0;i<soup.length;i+=3){
    const x=soup[i],y=soup[i+1],z=soup[i+2];
    if(x<minx)minx=x; if(x>maxx)maxx=x;
    if(y<miny)miny=y; if(y>maxy)maxy=y;
    if(z<minz)minz=z; if(z>maxz)maxz=z;
  }
  const diag=Math.hypot(maxx-minx,maxy-miny,maxz-minz)||1;
  const inv=1/(diag*1e-6);
  let size=1; while(size<nc*2) size<<=1;
  const mask=size-1;
  const table=new Int32Array(size).fill(-1);
  const qx=new Int32Array(nc),qy=new Int32Array(nc),qz=new Int32Array(nc);
  const upos=new Float32Array(nc*3);
  const remap=new Uint32Array(nc);
  let U=0;
  for(let i=0;i<nc;i++){
    const x=soup[i*3],y=soup[i*3+1],z=soup[i*3+2];
    const ix=Math.round((x-minx)*inv),iy=Math.round((y-miny)*inv),iz=Math.round((z-minz)*inv);
    let h=(Math.imul(ix,73856093)^Math.imul(iy,19349663)^Math.imul(iz,83492791))&mask;
    let found=-1;
    for(;;){
      const t=table[h];
      if(t<0)break;
      if(qx[t]===ix&&qy[t]===iy&&qz[t]===iz){found=t;break;}
      h=(h+1)&mask;
    }
    if(found<0){
      found=U++; table[h]=found; qx[found]=ix;qy[found]=iy;qz[found]=iz;
      upos[found*3]=x;upos[found*3+1]=y;upos[found*3+2]=z;
    }
    remap[i]=found;
  }
  // zero-area slivers with three distinct vertices stay: dropping them would open the mesh
  const idxTmp=new Uint32Array(F0*3),fmap=new Int32Array(F0).fill(-1);
  let F=0;
  for(let f=0;f<F0;f++){
    const a=remap[3*f],b=remap[3*f+1],c=remap[3*f+2];
    if(a===b||b===c||a===c)continue;
    idxTmp[3*F]=a;idxTmp[3*F+1]=b;idxTmp[3*F+2]=c;fmap[f]=F;F++;
  }
  const idx=idxTmp.slice(0,F*3);
  // signed volume -> orient outward
  const cx=(minx+maxx)/2,cy=(miny+maxy)/2,cz=(minz+maxz)/2;
  let vol=0;
  for(let f=0;f<F;f++){
    const a=idx[3*f]*3,b=idx[3*f+1]*3,c=idx[3*f+2]*3;
    const ax=upos[a]-cx,ay=upos[a+1]-cy,az=upos[a+2]-cz;
    const bx=upos[b]-cx,by=upos[b+1]-cy,bz=upos[b+2]-cz;
    const qx_=upos[c]-cx,qy_=upos[c+1]-cy,qz_=upos[c+2]-cz;
    vol+=ax*(by*qz_-bz*qy_)+ay*(bz*qx_-bx*qz_)+az*(bx*qy_-by*qx_);
  }
  let flipped=false;
  if(vol<0){
    flipped=true;
    for(let f=0;f<F;f++){const t=idx[3*f+1];idx[3*f+1]=idx[3*f+2];idx[3*f+2]=t;}
  }
  const s=1/diag;
  const pos=new Float32Array(U*3);
  for(let v=0;v<U;v++){
    pos[3*v]=(upos[3*v]-cx)*s;pos[3*v+1]=(upos[3*v+1]-cy)*s;pos[3*v+2]=(upos[3*v+2]-cz)*s;
  }
  return {pos,idx,flipped,scale:diag,center:[cx,cy,cz],droppedFaces:F0-F,fmap};
}

/* ---------- topology ---------- */
function buildTopology(pos,idx){
  const V=pos.length/3,F=idx.length/3;
  const fn=new Float32Array(F*3),fa=new Float32Array(F),fc=new Float32Array(F*3),flat=new Uint8Array(F);
  const vnA=new Float64Array(V*3);
  for(let f=0;f<F;f++){
    const ia=idx[3*f],ib=idx[3*f+1],ic=idx[3*f+2];
    const a=ia*3,b=ib*3,c=ic*3;
    const ux=pos[b]-pos[a],uy=pos[b+1]-pos[a+1],uz=pos[b+2]-pos[a+2];
    const vx=pos[c]-pos[a],vy=pos[c+1]-pos[a+1],vz=pos[c+2]-pos[a+2];
    const nx=uy*vz-uz*vy,ny=uz*vx-ux*vz,nz=ux*vy-uy*vx;
    const l=Math.hypot(nx,ny,nz)||1e-30;
    fa[f]=l*0.5;
    // sliver thinner than 1e-6 of the model: its normal is only rounding noise, the metrics must ignore it
    if(l<1e-6*Math.max(Math.hypot(ux,uy,uz),Math.hypot(vx,vy,vz),Math.hypot(ux-vx,uy-vy,uz-vz)))flat[f]=1;
    fn[3*f]=nx/l;fn[3*f+1]=ny/l;fn[3*f+2]=nz/l;
    fc[3*f]=(pos[a]+pos[b]+pos[c])/3;fc[3*f+1]=(pos[a+1]+pos[b+1]+pos[c+1])/3;fc[3*f+2]=(pos[a+2]+pos[b+2]+pos[c+2])/3;
    for(const v of [ia,ib,ic]){vnA[3*v]+=nx;vnA[3*v+1]+=ny;vnA[3*v+2]+=nz;}
  }
  const vn=new Float32Array(V*3);
  for(let v=0;v<V;v++){
    const l=Math.hypot(vnA[3*v],vnA[3*v+1],vnA[3*v+2]);
    if(l>1e-30){vn[3*v]=vnA[3*v]/l;vn[3*v+1]=vnA[3*v+1]/l;vn[3*v+2]=vnA[3*v+2]/l;}
    else{vn[3*v+2]=1;}
  }
  // unique edges via open addressing
  let size=1;while(size<F*6)size<<=1;
  const mask=size-1;
  const klo=new Int32Array(size).fill(-1),khi=new Int32Array(size),kv=new Int32Array(size);
  const ea=new Int32Array(F*3),eb=new Int32Array(F*3),ef0=new Int32Array(F*3).fill(-1),ef1=new Int32Array(F*3).fill(-1);
  const ek0=new Int8Array(F*3),ek1=new Int8Array(F*3);
  const faceEdge=new Int32Array(F*3),nbr=new Int32Array(F*3).fill(-1),nbrE=new Int32Array(F*3).fill(-1);
  let E=0;const badNM=[],badOri=[];
  for(let f=0;f<F;f++){
    for(let k=0;k<3;k++){
      const a=idx[3*f+k],b=idx[3*f+(k+1)%3];
      const lo=a<b?a:b,hi=a<b?b:a;
      let h=(Math.imul(lo,73856093)^Math.imul(hi,19349663))&mask;
      let e=-1;
      for(;;){
        if(klo[h]<0)break;
        if(klo[h]===lo&&khi[h]===hi){e=kv[h];break;}
        h=(h+1)&mask;
      }
      if(e<0){
        e=E++;klo[h]=lo;khi[h]=hi;kv[h]=e;
        ea[e]=lo;eb[e]=hi;ef0[e]=f;ek0[e]=k;
        faceEdge[3*f+k]=e;
      }else{
        faceEdge[3*f+k]=e;
        if(ef1[e]>=0){badNM.push(e);}
        else{
          // the second face must run the shared edge in the opposite direction, otherwise one face is flipped
          const g0=ef0[e];if(idx[3*g0+ek0[e]]===a)badOri.push(e);
          ef1[e]=f;ek1[e]=k;
          const g=ef0[e];
          nbr[3*f+k]=g;nbrE[3*f+k]=e;
          nbr[3*g+ek0[e]]=f;nbrE[3*g+ek0[e]]=e;
        }
      }
    }
  }
  const eaE=ea.slice(0,E),ebE=eb.slice(0,E),ef0E=ef0.slice(0,E),ef1E=ef1.slice(0,E);
  const elen=new Float32Array(E);
  for(let e=0;e<E;e++){
    const a=eaE[e]*3,b=ebE[e]*3;
    elen[e]=Math.hypot(pos[a]-pos[b],pos[a+1]-pos[b+1],pos[a+2]-pos[b+2]);
  }
  // vertex CSR
  const deg=new Int32Array(V+1);
  for(let e=0;e<E;e++){deg[eaE[e]]++;deg[ebE[e]]++;}
  const vstart=new Int32Array(V+1);
  for(let v=0;v<V;v++)vstart[v+1]=vstart[v]+deg[v];
  const fill=vstart.slice(0,V);
  const vlist=new Int32Array(vstart[V]),vedge=new Int32Array(vstart[V]);
  for(let e=0;e<E;e++){let p=fill[eaE[e]]++;vlist[p]=ebE[e];vedge[p]=e;p=fill[ebE[e]]++;vlist[p]=eaE[e];vedge[p]=e;}
  return {V,F,E,pos,idx,flat,fn,fa,fc,vn,ea:eaE,eb:ebE,ef0:ef0E,ef1:ef1E,elen,faceEdge,nbr,nbrE,vstart,vlist,vedge,badNM:[...new Set(badNM)],badOri};
}

/* ---------- helpers ---------- */
function percentilePos(arr,p){
  let n=0;for(let i=0;i<arr.length;i++)if(arr[i]>0)n++;
  if(!n)return 1;
  const tmp=new Float32Array(n);let j=0;
  for(let i=0;i<arr.length;i++)if(arr[i]>0)tmp[j++]=arr[i];
  tmp.sort();
  return tmp[Math.min(n-1,Math.floor(p*(n-1)))]||1;
}
function smoothField(topo,field,iters){
  const {V,vstart,vlist}=topo;
  let a=Float32Array.from(field),b=new Float32Array(V);
  for(let it=0;it<iters;it++){
    for(let v=0;v<V;v++){
      const s=vstart[v],e=vstart[v+1];
      if(e===s){b[v]=a[v];continue;}
      let m=0;for(let j=s;j<e;j++)m+=a[vlist[j]];
      b[v]=0.5*a[v]+0.5*m/(e-s);
    }
    const t=a;a=b;b=t;
  }
  return a;
}
function edgesFromVertexField(topo,vN){
  const {E,ea,eb}=topo;const eN=new Float32Array(E);
  for(let e=0;e<E;e++)eN[e]=0.5*(vN[ea[e]]+vN[eb[e]]);
  return eN;
}

/* ---------- metric 1: concave dihedral edges ---------- */
function metricDihedral(topo,capDeg){
  const {V,F,E,fn,flat,fc,ef0,ef1,ea,eb}=topo;
  const cap=capDeg*Math.PI/180;
  const eN=new Float32Array(E),fN=new Float32Array(F),vN=new Float32Array(V);
  for(let e=0;e<E;e++){
    const f=ef0[e],g=ef1[e];if(g<0||flat[f]||flat[g])continue;
    let d=fn[3*f]*fn[3*g]+fn[3*f+1]*fn[3*g+1]+fn[3*f+2]*fn[3*g+2];
    if(d>1)d=1;else if(d<-1)d=-1;
    const ang=Math.acos(d);
    if(ang<1e-4)continue;
    const s=(fn[3*f]-fn[3*g])*(fc[3*f]-fc[3*g])+(fn[3*f+1]-fn[3*g+1])*(fc[3*f+1]-fc[3*g+1])+(fn[3*f+2]-fn[3*g+2])*(fc[3*f+2]-fc[3*g+2]);
    if(s<0){
      const v=Math.min(1,ang/cap);
      eN[e]=v;
      if(v>fN[f])fN[f]=v;if(v>fN[g])fN[g]=v;
      if(v>vN[ea[e]])vN[ea[e]]=v;if(v>vN[eb[e]])vN[eb[e]]=v;
    }
  }
  return {eN,vN,fN};
}

/* ---------- metric 2: cotangent mean curvature (concave part) ---------- */
function metricCurvature(topo,smoothIters){
  const {V,F,idx,pos,fa,vn}=topo;
  const S=new Float64Array(V*3),A=new Float64Array(V);
  const clampCot=c=>c>50?50:(c<-50?-50:c);
  for(let f=0;f<F;f++){
    const i0=idx[3*f],i1=idx[3*f+1],i2=idx[3*f+2];
    const tri=[i0,i1,i2];
    for(let k=0;k<3;k++){
      const r=tri[k],p=tri[(k+1)%3],q=tri[(k+2)%3];
      const rx=pos[3*r],ry=pos[3*r+1],rz=pos[3*r+2];
      const e1x=pos[3*p]-rx,e1y=pos[3*p+1]-ry,e1z=pos[3*p+2]-rz;
      const e2x=pos[3*q]-rx,e2y=pos[3*q+1]-ry,e2z=pos[3*q+2]-rz;
      const dot=e1x*e2x+e1y*e2y+e1z*e2z;
      const cx=e1y*e2z-e1z*e2y,cy=e1z*e2x-e1x*e2z,cz=e1x*e2y-e1y*e2x;
      const cot=clampCot(dot/(Math.hypot(cx,cy,cz)||1e-30));
      const dx=pos[3*q]-pos[3*p],dy=pos[3*q+1]-pos[3*p+1],dz=pos[3*q+2]-pos[3*p+2];
      S[3*p]+=cot*dx;S[3*p+1]+=cot*dy;S[3*p+2]+=cot*dz;
      S[3*q]-=cot*dx;S[3*q+1]-=cot*dy;S[3*q+2]-=cot*dz;
    }
    const a3=fa[f]/3;A[i0]+=a3;A[i1]+=a3;A[i2]+=a3;
  }
  // concavity: positive where surface is concave (vec points along outward normal)
  const cv=new Float32Array(V);
  for(let v=0;v<V;v++){
    if(A[v]<=0)continue;
    const k=1/(2*A[v]);
    cv[v]=0.5*k*(S[3*v]*vn[3*v]+S[3*v+1]*vn[3*v+1]+S[3*v+2]*vn[3*v+2]);
  }
  const sm=smoothField(topo,cv,smoothIters);
  const raw=new Float32Array(V);
  for(let v=0;v<V;v++)raw[v]=sm[v]>0?sm[v]:0;
  const ref=percentilePos(raw,0.98);
  const vN=new Float32Array(V);
  for(let v=0;v<V;v++)vN[v]=Math.min(1,raw[v]/ref);
  return {vN,eN:edgesFromVertexField(topo,vN),fN:null,ref};
}

/* ---------- BVH ---------- */
function bvhSelect(order,cen,axis,lo,hi,k){
  while(hi>lo){
    const pivot=cen[order[(lo+hi)>>1]*3+axis];
    let i=lo,j=hi;
    while(i<=j){
      while(cen[order[i]*3+axis]<pivot)i++;
      while(cen[order[j]*3+axis]>pivot)j--;
      if(i<=j){const t=order[i];order[i]=order[j];order[j]=t;i++;j--;}
    }
    if(k<=j)hi=j;else if(k>=i)lo=i;else return;
  }
}
function buildBVH(pos,idx){
  const F=idx.length/3;
  const tmin=new Float32Array(F*3),tmax=new Float32Array(F*3),cen=new Float32Array(F*3);
  for(let f=0;f<F;f++){
    const a=idx[3*f]*3,b=idx[3*f+1]*3,c=idx[3*f+2]*3;
    for(let k=0;k<3;k++){
      const x=pos[a+k],y=pos[b+k],z=pos[c+k];
      const lo=Math.min(x,y,z),hi=Math.max(x,y,z);
      tmin[3*f+k]=lo;tmax[3*f+k]=hi;cen[3*f+k]=(lo+hi)*0.5;
    }
  }
  const order=new Uint32Array(F);for(let i=0;i<F;i++)order[i]=i;
  const N=F+2;
  const bb=new Float32Array(6*N),left=new Int32Array(N).fill(-1),start=new Int32Array(N),cnt=new Int32Array(N);
  let nn=1;start[0]=0;cnt[0]=F;
  const stack=[0];
  while(stack.length){
    const n=stack.pop(),s=start[n],c=cnt[n];
    let x0=Infinity,y0=Infinity,z0=Infinity,x1=-Infinity,y1=-Infinity,z1=-Infinity;
    let cx0=Infinity,cy0=Infinity,cz0=Infinity,cx1=-Infinity,cy1=-Infinity,cz1=-Infinity;
    for(let i=s;i<s+c;i++){
      const t=order[i]*3;
      if(tmin[t]<x0)x0=tmin[t];if(tmin[t+1]<y0)y0=tmin[t+1];if(tmin[t+2]<z0)z0=tmin[t+2];
      if(tmax[t]>x1)x1=tmax[t];if(tmax[t+1]>y1)y1=tmax[t+1];if(tmax[t+2]>z1)z1=tmax[t+2];
      const a=cen[t],b=cen[t+1],d=cen[t+2];
      if(a<cx0)cx0=a;if(a>cx1)cx1=a;if(b<cy0)cy0=b;if(b>cy1)cy1=b;if(d<cz0)cz0=d;if(d>cz1)cz1=d;
    }
    const o=n*6;bb[o]=x0;bb[o+1]=y0;bb[o+2]=z0;bb[o+3]=x1;bb[o+4]=y1;bb[o+5]=z1;
    if(c<=4)continue;
    const ex=cx1-cx0,ey=cy1-cy0,ez=cz1-cz0;
    const axis=ex>=ey&&ex>=ez?0:(ey>=ez?1:2);
    const mid=s+(c>>1);
    bvhSelect(order,cen,axis,s,s+c-1,mid);
    const l=nn;nn+=2;left[n]=l;
    start[l]=s;cnt[l]=mid-s;start[l+1]=mid;cnt[l+1]=s+c-mid;
    stack.push(l,l+1);
  }
  return {bb,left,start,cnt,order,pos,idx,nodes:nn};
}
function rayTri(pos,idx,f,ox,oy,oz,dx,dy,dz){
  const a=idx[3*f]*3,b=idx[3*f+1]*3,c=idx[3*f+2]*3;
  const e1x=pos[b]-pos[a],e1y=pos[b+1]-pos[a+1],e1z=pos[b+2]-pos[a+2];
  const e2x=pos[c]-pos[a],e2y=pos[c+1]-pos[a+1],e2z=pos[c+2]-pos[a+2];
  const px=dy*e2z-dz*e2y,py=dz*e2x-dx*e2z,pz=dx*e2y-dy*e2x;
  const det=e1x*px+e1y*py+e1z*pz;
  if(det>-1e-20&&det<1e-20)return Infinity;
  const inv=1/det;
  const tx=ox-pos[a],ty=oy-pos[a+1],tz=oz-pos[a+2];
  const u=(tx*px+ty*py+tz*pz)*inv;
  if(u<0||u>1)return Infinity;
  const qx=ty*e1z-tz*e1y,qy=tz*e1x-tx*e1z,qz=tx*e1y-ty*e1x;
  const v=(dx*qx+dy*qy+dz*qz)*inv;
  if(v<0||u+v>1)return Infinity;
  const t=(e2x*qx+e2y*qy+e2z*qz)*inv;
  return t>1e-9?t:Infinity;
}
const _bvhStack=new Int32Array(128);
function _slab(bb,o,ox,oy,oz,ix,iy,iz,tmax){
  let t0=(bb[o]-ox)*ix,t1=(bb[o+3]-ox)*ix;
  let tn=t0<t1?t0:t1,tf=t0<t1?t1:t0;
  t0=(bb[o+1]-oy)*iy;t1=(bb[o+4]-oy)*iy;
  let a=t0<t1?t0:t1,b=t0<t1?t1:t0;
  if(a>tn)tn=a;if(b<tf)tf=b;
  t0=(bb[o+2]-oz)*iz;t1=(bb[o+5]-oz)*iz;
  a=t0<t1?t0:t1;b=t0<t1?t1:t0;
  if(a>tn)tn=a;if(b<tf)tf=b;
  return tf>=0&&tn<=tf&&tn<=tmax;
}
function rayClosest(B,ox,oy,oz,dx,dy,dz){
  const {bb,left,start,cnt,order,pos,idx}=B;
  const ix=1/(dx||1e-20),iy=1/(dy||1e-20),iz=1/(dz||1e-20);
  let best=Infinity,bf=-1,sp=0;_bvhStack[sp++]=0;
  while(sp>0){
    const n=_bvhStack[--sp];
    if(!_slab(bb,n*6,ox,oy,oz,ix,iy,iz,best))continue;
    if(left[n]<0){
      const s=start[n],e=s+cnt[n];
      for(let i=s;i<e;i++){
        const f=order[i];
        const t=rayTri(pos,idx,f,ox,oy,oz,dx,dy,dz);
        if(t<best){best=t;bf=f;}
      }
    }else{_bvhStack[sp++]=left[n];_bvhStack[sp++]=left[n]+1;}
  }
  return bf<0?null:{t:best,face:bf};
}

/* ---------- segmentation: multi-source Dijkstra, crossing a cavity edge is expensive ---------- */
function segmentFaces(topo,eN,seedFaces,seedLabels,lambda,gamma,wall,locked){
  const {F,nbr,nbrE,fc}=topo;
  const dist=new Float64Array(F).fill(Infinity);
  const lab=new Uint8Array(F).fill(255);
  const cap=3*F+seedFaces.length+8;
  const hk=new Float64Array(cap),hv=new Int32Array(cap);
  let hn=0;
  const push=(k,v)=>{let i=hn++;while(i>0){const p=(i-1)>>1;if(hk[p]<=k)break;hk[i]=hk[p];hv[i]=hv[p];i=p;}hk[i]=k;hv[i]=v;};
  for(let i=0;i<seedFaces.length;i++){
    const f=seedFaces[i];
    if(locked&&locked[f]!==255)continue;
    if(dist[f]>0){dist[f]=0;lab[f]=seedLabels[i];push(0,f);}
  }
  while(hn>0){
    const d=hk[0],f=hv[0];
    hn--;
    if(hn>0){
      const k=hk[hn],v=hv[hn];let i=0;
      for(;;){let c=2*i+1;if(c>=hn)break;if(c+1<hn&&hk[c+1]<hk[c])c++;if(hk[c]>=k)break;hk[i]=hk[c];hv[i]=hv[c];i=c;}
      hk[i]=k;hv[i]=v;
    }
    if(d>dist[f])continue;
    for(let k=0;k<3;k++){
      const g=nbr[3*f+k];if(g<0)continue;
      if(locked&&locked[g]!==255)continue;
      if(wall&&wall[nbrE[3*f+k]])continue;
      const w=eN[nbrE[3*f+k]];
      const pen=gamma===1?w:Math.pow(w,gamma);
      // barrier cost is ABSOLUTE (units of model diagonal), so it does not weaken on denser meshes
      const step=Math.hypot(fc[3*f]-fc[3*g],fc[3*f+1]-fc[3*g+1],fc[3*f+2]-fc[3*g+2])+lambda*pen;
      const nd=d+step;
      if(nd<dist[g]){dist[g]=nd;lab[g]=lab[f];push(nd,g);}
    }
  }
  if(locked)for(let f=0;f<F;f++)if(locked[f]!==255)lab[f]=locked[f];
  return lab;
}
/* Majority filter on face labels: removes single-triangle spikes and "hooks" along color boundaries.
   A face takes the label shared by >=2 of its 3 neighbors. Never crosses cut walls, never touches frozen faces. */
function smoothLabels(topo,labels,wall,locked,iters){
  const {F,nbr,nbrE}=topo;
  let cur=labels;
  for(let it=0;it<iters;it++){
    const nxt=new Uint8Array(cur);let changed=0;
    for(let f=0;f<F;f++){
      const l=cur[f];if(l===255)continue;
      if(locked&&locked[f]!==255)continue;
      let a=255,b=255,c=255;
      const g0=nbr[3*f],g1=nbr[3*f+1],g2=nbr[3*f+2];
      if(g0>=0&&!(wall&&wall[nbrE[3*f]]))a=cur[g0];
      if(g1>=0&&!(wall&&wall[nbrE[3*f+1]]))b=cur[g1];
      if(g2>=0&&!(wall&&wall[nbrE[3*f+2]]))c=cur[g2];
      let m=255;
      if(a!==255&&(a===b||a===c))m=a;else if(b!==255&&b===c)m=b;
      if(m!==255&&m!==l){nxt[f]=m;changed++;}
    }
    cur=nxt;if(!changed)break;
  }
  return cur;
}
function boundaryStats(topo,labels,eN,thr){
  const {E,ef0,ef1,elen}=topo;
  let L=0,Lc=0,Lh=0,n=0,Lall=0,Lcall=0;
  for(let e=0;e<E;e++){
    const f=ef0[e],g=ef1[e];if(g<0)continue;
    const l=elen[e];Lall+=l;Lcall+=l*eN[e];
    if(labels[f]!==labels[g]&&labels[f]!==255&&labels[g]!==255){L+=l;Lc+=l*eN[e];if(eN[e]>=thr)Lh+=l;n++;}
  }
  return {n,length:L,meanCav:L?Lc/L:0,fracHigh:L?Lh/L:0,meshMean:Lall?Lcall/Lall:0};
}

/* ---------- procedural test models (soup: Float32Array, 9 floats per triangle) ---------- */
function soupFromIndexed(pos,idx){
  const F=idx.length/3,s=new Float32Array(F*9);
  for(let f=0;f<F;f++)for(let k=0;k<3;k++){
    const v=idx[3*f+k];s[9*f+3*k]=pos[3*v];s[9*f+3*k+1]=pos[3*v+1];s[9*f+3*k+2]=pos[3*v+2];
  }
  return s;
}
function makeFigurineSoup(){
  // lathe: p-norm union of ellipsoids -> neck, waist; plus a belt groove and a mild asymmetry
  const prims=[{z:0.86,a:0.16,b:0.16},{z:0.50,a:0.20,b:0.26},{z:0.30,a:0.16,b:0.15}];
  const zmin=0.15,zmax=1.02,P=8;
  const prof=(z,th)=>{
    let s=0;
    for(const p of prims){const t=(z-p.z)/p.b;if(Math.abs(t)<1)s+=Math.pow(p.a*Math.sqrt(1-t*t),P);}
    let r=Math.pow(s,1/P);
    r*=1-0.07*Math.exp(-Math.pow((z-0.40)/0.012,2));
    r*=1+0.05*Math.cos(2*th)*Math.exp(-Math.pow((z-0.5)/0.2,2));
    return r;
  };
  const NZ=300,NT=256;
  const pos=[],idx=[];
  pos.push(0,0,zmin);const bot=0;
  for(let j=1;j<NZ;j++){
    const t=j/NZ,z=zmin+(zmax-zmin)*(1-Math.cos(Math.PI*t))/2;
    for(let i=0;i<NT;i++){const th=i/NT*Math.PI*2,r=prof(z,th);pos.push(r*Math.cos(th),r*Math.sin(th),z);}
  }
  pos.push(0,0,zmax);const top=(1+(NZ-1)*NT);
  const ring=(j,i)=>1+(j-1)*NT+(i%NT);
  for(let i=0;i<NT;i++){idx.push(bot,ring(1,i+1),ring(1,i));}
  for(let j=1;j<NZ-1;j++)for(let i=0;i<NT;i++){
    const a=ring(j,i),b=ring(j,i+1),c=ring(j+1,i),d=ring(j+1,i+1);
    idx.push(a,b,c, b,d,c);
  }
  for(let i=0;i<NT;i++){idx.push(top,ring(NZ-1,i),ring(NZ-1,i+1));}
  return soupFromIndexed(Float32Array.from(pos),Uint32Array.from(idx));
}
function makeRockSoup(){
  const t=(1+Math.sqrt(5))/2;
  let vs=[[-1,t,0],[1,t,0],[-1,-t,0],[1,-t,0],[0,-1,t],[0,1,t],[0,-1,-t],[0,1,-t],[t,0,-1],[t,0,1],[-t,0,-1],[-t,0,1]].map(v=>{const l=Math.hypot(...v);return v.map(x=>x/l);});
  let fs=[[0,11,5],[0,5,1],[0,1,7],[0,7,10],[0,10,11],[1,5,9],[5,11,4],[11,10,2],[10,7,6],[7,1,8],[3,9,4],[3,4,2],[3,2,6],[3,6,8],[3,8,9],[4,9,5],[2,4,11],[6,2,10],[8,6,7],[9,8,1]];
  for(let lv=0;lv<6;lv++){
    const mid=new Map(),nf=[];
    const getMid=(a,b)=>{
      const k=a<b?a*1e7+b:b*1e7+a;
      let m=mid.get(k);
      if(m===undefined){const p=[(vs[a][0]+vs[b][0])/2,(vs[a][1]+vs[b][1])/2,(vs[a][2]+vs[b][2])/2];const l=Math.hypot(...p);m=vs.length;vs.push(p.map(x=>x/l));mid.set(k,m);}
      return m;
    };
    for(const [a,b,c] of fs){const ab=getMid(a,b),bc=getMid(b,c),ca=getMid(c,a);nf.push([a,ab,ca],[b,bc,ab],[c,ca,bc],[ab,bc,ca]);}
    fs=nf;
  }
  const hash=(x,y,z)=>{let h=Math.imul(x,374761393)^Math.imul(y,668265263)^Math.imul(z,2147483647);h=Math.imul(h^h>>>13,1274126177);return((h^h>>>16)>>>0)/4294967296;};
  const sm=u=>u*u*(3-2*u);
  const vnoise=(x,y,z)=>{
    const xi=Math.floor(x),yi=Math.floor(y),zi=Math.floor(z),xf=sm(x-xi),yf=sm(y-yi),zf=sm(z-zi);
    const L=(a,b,c)=>hash(xi+a,yi+b,zi+c);
    const x00=L(0,0,0)*(1-xf)+L(1,0,0)*xf,x10=L(0,1,0)*(1-xf)+L(1,1,0)*xf,x01=L(0,0,1)*(1-xf)+L(1,0,1)*xf,x11=L(0,1,1)*(1-xf)+L(1,1,1)*xf;
    return (x00*(1-yf)+x10*yf)*(1-zf)+(x01*(1-yf)+x11*yf)*zf;
  };
  const pos=new Float32Array(vs.length*3);
  for(let i=0;i<vs.length;i++){
    const [x,y,z]=vs[i];
    let f=0,amp=0.5,fr=1.6;for(let o=0;o<4;o++){f+=amp*vnoise(x*fr+7,y*fr+3,z*fr+11);amp*=0.5;fr*=2.1;}
    const rv=1-Math.abs(vnoise(x*2.2+30,y*2.2+5,z*2.2+9)*2-1);  // ridge at noise==0.5
    const r=1+0.35*(f-0.45)-0.22*Math.pow(rv,8);
    pos[3*i]=x*r;pos[3*i+1]=y*r;pos[3*i+2]=z*r;
  }
  const idx=new Uint32Array(fs.length*3);
  for(let i=0;i<fs.length;i++){idx[3*i]=fs[i][0];idx[3*i+1]=fs[i][1];idx[3*i+2]=fs[i][2];}
  return soupFromIndexed(pos,idx);
}


/* ---------- live-wire: shortest path along mesh edges, cheap inside cavities ---------- */
function vertexMaxCavity(topo,eN){
  const {V,E,ea,eb}=topo;const m=new Float32Array(V);
  for(let e=0;e<E;e++){const x=eN[e];if(x>m[ea[e]])m[ea[e]]=x;if(x>m[eb[e]])m[eb[e]]=x;}
  return m;
}
// from vertex `start` walk neighbors within `radius` (euclid, around point p) and return the one with the highest cavity
function snapToCavity(topo,vMax,px,py,pz,start,radius){
  if(!(radius>0))return start;
  const {pos,vstart,vlist}=topo;
  const seen=new Set([start]),stack=[start];
  let best=start,bv=vMax[start];
  while(stack.length){
    const v=stack.pop();
    for(let j=vstart[v];j<vstart[v+1];j++){
      const u=vlist[j];if(seen.has(u))continue;seen.add(u);
      if(Math.hypot(pos[3*u]-px,pos[3*u+1]-py,pos[3*u+2]-pz)>radius)continue;
      stack.push(u);
      if(vMax[u]>bv+1e-6){bv=vMax[u];best=u;}
    }
    if(seen.size>200000)break;
  }
  return best;
}
function unsignedDihedral(topo,capDeg){
  const {E,fn,flat,ef0,ef1}=topo;const cap=capDeg*Math.PI/180,eU=new Float32Array(E);
  for(let e=0;e<E;e++){
    const f=ef0[e],g=ef1[e];if(g<0||flat[f]||flat[g])continue;
    let d=fn[3*f]*fn[3*g]+fn[3*f+1]*fn[3*g+1]+fn[3*f+2]*fn[3*g+2];
    if(d>1)d=1;else if(d<-1)d=-1;
    const a=Math.acos(d);if(a>1e-4)eU[e]=Math.min(1,a/cap);
  }
  return eU;
}
// K = pull towards cavities, Wd = 'straightness': penalty for leaving the plane through src, dst and the mean surface normal
function shortestEdgePath(topo,eN,src,dst,K,Wd){
  const {V,E,vstart,vlist,vedge,elen,pos,ea,eb,vn}=topo;
  if(src===dst)return {edges:[],verts:[src]};
  let useS=Wd>0,sx=0,sy=0,sz=0,pnx=0,pny=0,pnz=0;
  if(useS){
    sx=pos[3*src];sy=pos[3*src+1];sz=pos[3*src+2];
    const cx=pos[3*dst]-sx,cy=pos[3*dst+1]-sy,cz=pos[3*dst+2]-sz;
    const ax=vn[3*src]+vn[3*dst],ay=vn[3*src+1]+vn[3*dst+1],az=vn[3*src+2]+vn[3*dst+2];
    pnx=cy*az-cz*ay;pny=cz*ax-cx*az;pnz=cx*ay-cy*ax;
    const l=Math.hypot(pnx,pny,pnz);
    if(l<1e-12)useS=false;else{pnx/=l;pny/=l;pnz/=l;}
  }
  let H=topo._H;
  if(!H){H=topo._H={dist:new Float64Array(V),pv:new Int32Array(V),pe:new Int32Array(V),stamp:new Uint32Array(V),cur:0,hk:new Float64Array(2*E+8),hv:new Int32Array(2*E+8)};}
  const {dist,pv,pe,stamp,hk,hv}=H;
  const cur=++H.cur;
  let hn=0;
  const push=(k,v)=>{let i=hn++;while(i>0){const p=(i-1)>>1;if(hk[p]<=k)break;hk[i]=hk[p];hv[i]=hv[p];i=p;}hk[i]=k;hv[i]=v;};
  stamp[src]=cur;dist[src]=0;pv[src]=-1;pe[src]=-1;push(0,src);
  let found=false;
  while(hn>0){
    const d=hk[0],v=hv[0];hn--;
    if(hn>0){const k=hk[hn],x=hv[hn];let i=0;for(;;){let c=2*i+1;if(c>=hn)break;if(c+1<hn&&hk[c+1]<hk[c])c++;if(hk[c]>=k)break;hk[i]=hk[c];hv[i]=hv[c];i=c;}hk[i]=k;hv[i]=x;}
    if(stamp[v]===cur&&d>dist[v])continue;
    if(v===dst){found=true;break;}
    for(let j=vstart[v];j<vstart[v+1];j++){
      const u=vlist[j],e=vedge[j];
      const t=1-eN[e];
      let fac=1+K*t*t;
      if(useS){
        const a=ea[e]*3,b=eb[e]*3;
        const dp=((pos[a]+pos[b])*0.5-sx)*pnx+((pos[a+1]+pos[b+1])*0.5-sy)*pny+((pos[a+2]+pos[b+2])*0.5-sz)*pnz;
        const q=dp/0.01;fac+=Wd*q*q;
      }
      const nd=d+elen[e]*fac;
      if(stamp[u]!==cur||nd<dist[u]){stamp[u]=cur;dist[u]=nd;pv[u]=v;pe[u]=e;push(nd,u);}
    }
  }
  if(!found)return null;
  const edges=[],verts=[];
  for(let v=dst;v!==src;v=pv[v]){edges.push(pe[v]);verts.push(v);}
  verts.push(src);edges.reverse();verts.reverse();
  return {edges,verts};
}

/* ---------- modifier volume from a color region: extract -> decimate (QEM, boundary kept) -> thicken into a closed slab ---------- */
function extractSubmesh(pos,idx,keep){
  const V=pos.length/3,F=idx.length/3,map=new Int32Array(V).fill(-1);let nv=0,nf=0;
  for(let f=0;f<F;f++)if(keep(f)){nf++;for(let k=0;k<3;k++){const v=idx[3*f+k];if(map[v]<0)map[v]=nv++;}}
  const p=new Float64Array(nv*3),ix=new Uint32Array(nf*3);let q=0;
  for(let v=0;v<V;v++)if(map[v]>=0){p[3*map[v]]=pos[3*v];p[3*map[v]+1]=pos[3*v+1];p[3*map[v]+2]=pos[3*v+2];}
  for(let f=0;f<F;f++)if(keep(f)){for(let k=0;k<3;k++)ix[q++]=map[idx[3*f+k]];}
  return {pos:p,idx:ix};
}
// tol: mm. Collapses always continue down to maxFaces, and beyond that while the error stays within tol.
function decimateMesh(pos,idx,tol,maxFaces,minFaces){
  const V=pos.length/3,F0=idx.length/3,P=Float64Array.from(pos),fv=Int32Array.from(idx);
  const vf=new Array(V);for(let v=0;v<V;v++)vf[v]=[];
  for(let f=0;f<F0;f++)for(let k=0;k<3;k++)vf[fv[3*f+k]].push(f);
  const alive=f=>fv[3*f]>=0;
  const Q=new Float64Array(V*10),isB=new Uint8Array(V),ver=new Int32Array(V),vdead=new Uint8Array(V);
  const addPlane=(v,a,b,c,d,w)=>{const o=v*10;Q[o]+=w*a*a;Q[o+1]+=w*a*b;Q[o+2]+=w*a*c;Q[o+3]+=w*a*d;Q[o+4]+=w*b*b;Q[o+5]+=w*b*c;Q[o+6]+=w*b*d;Q[o+7]+=w*c*c;Q[o+8]+=w*c*d;Q[o+9]+=w*d*d;};
  const nrm=(a,b,c,out)=>{
    const ux=P[3*b]-P[3*a],uy=P[3*b+1]-P[3*a+1],uz=P[3*b+2]-P[3*a+2],vx=P[3*c]-P[3*a],vy=P[3*c+1]-P[3*a+1],vz=P[3*c+2]-P[3*a+2];
    out[0]=uy*vz-uz*vy;out[1]=uz*vx-ux*vz;out[2]=ux*vy-uy*vx;
    return Math.hypot(out[0],out[1],out[2]);
  };
  const tmp=[0,0,0];
  const ecount=new Map();const ek=(a,b)=>a<b?a*V+b:b*V+a;
  for(let f=0;f<F0;f++){
    const a=fv[3*f],b=fv[3*f+1],c=fv[3*f+2];
    const l=nrm(a,b,c,tmp);if(l<1e-18)continue;
    const nx=tmp[0]/l,ny=tmp[1]/l,nz=tmp[2]/l;
    for(const v of [a,b,c])addPlane(v,nx,ny,nz,-(nx*P[3*a]+ny*P[3*a+1]+nz*P[3*a+2]),1);
    for(let k=0;k<3;k++){const k2=ek(fv[3*f+k],fv[3*f+(k+1)%3]);ecount.set(k2,(ecount.get(k2)||0)+1);}
  }
  for(let f=0;f<F0;f++){
    const l=nrm(fv[3*f],fv[3*f+1],fv[3*f+2],tmp);if(l<1e-18)continue;
    const nx=tmp[0]/l,ny=tmp[1]/l,nz=tmp[2]/l;
    for(let k=0;k<3;k++){
      const a=fv[3*f+k],b=fv[3*f+(k+1)%3];
      if(ecount.get(ek(a,b))!==1)continue;
      isB[a]=1;isB[b]=1;
      const ex=P[3*b]-P[3*a],ey=P[3*b+1]-P[3*a+1],ez=P[3*b+2]-P[3*a+2];
      let bx=ey*nz-ez*ny,by=ez*nx-ex*nz,bz=ex*ny-ey*nx;const bl=Math.hypot(bx,by,bz);if(bl<1e-18)continue;
      bx/=bl;by/=bl;bz/=bl;const d=-(bx*P[3*a]+by*P[3*a+1]+bz*P[3*a+2]);
      addPlane(a,bx,by,bz,d,6);addPlane(b,bx,by,bz,d,6);
    }
  }
  const err=(o1,o2,x,y,z)=>{
    let s=0;const q=(i)=>Q[o1+i]+Q[o2+i];
    return q(0)*x*x+2*q(1)*x*y+2*q(2)*x*z+2*q(3)*x+q(4)*y*y+2*q(5)*y*z+2*q(6)*y+q(7)*z*z+2*q(8)*z+q(9);
  };
  // heap of [cost,u,v,verU,verV]
  const H=[];
  const hpush=e=>{let i=H.length;H.push(e);while(i>0){const p=(i-1)>>1;if(H[p][0]<=e[0])break;H[i]=H[p];i=p;}H[i]=e;};
  const hpop=()=>{const top=H[0],last=H.pop();if(H.length){let i=0;const n=H.length;for(;;){let c=2*i+1;if(c>=n)break;if(c+1<n&&H[c+1][0]<H[c][0])c++;if(H[c][0]>=last[0])break;H[i]=H[c];i=c;}H[i]=last;}return top;};
  const best=(u,v)=>{ // best target among u, v, midpoint -> [cost,x,y,z]
    const ou=u*10,ov=v*10;
    const cand=[[P[3*u],P[3*u+1],P[3*u+2]],[P[3*v],P[3*v+1],P[3*v+2]],[(P[3*u]+P[3*v])/2,(P[3*u+1]+P[3*v+1])/2,(P[3*u+2]+P[3*v+2])/2]];
    let bi=-1,bc=Infinity;
    for(let i=0;i<3;i++){
      if(isB[u]&&!isB[v]&&i!==0)continue;
      if(isB[v]&&!isB[u]&&i!==1)continue;
      const c=err(ou,ov,cand[i][0],cand[i][1],cand[i][2]);if(c<bc){bc=c;bi=i;}
    }
    return bi<0?null:[bc,cand[bi][0],cand[bi][1],cand[bi][2]];
  };
  const nbrs=(v)=>{const s=new Set();for(const f of vf[v])if(alive(f))for(let k=0;k<3;k++){const w=fv[3*f+k];if(w!==v)s.add(w);}return s;};
  const pushEdge=(u,v)=>{const b=best(u,v);if(b)hpush([b[0],u,v,ver[u],ver[v]]);};
  for(let f=0;f<F0;f++)for(let k=0;k<3;k++){const a=fv[3*f+k],b=fv[3*f+(k+1)%3];if(a<b||ecount.get(ek(a,b))===1)pushEdge(a,b);}
  let faces=F0;const thr=tol*tol*3,n0=[0,0,0],n1=[0,0,0];
  const sharedOf=(u,v)=>{const r=[];for(const f of vf[u])if(alive(f)&&(fv[3*f]===v||fv[3*f+1]===v||fv[3*f+2]===v))r.push(f);return r;};
  while(H.length&&faces>minFaces){
    const e=H[0];
    if(vdead[e[1]]||vdead[e[2]]||e[3]!==ver[e[1]]||e[4]!==ver[e[2]]){hpop();continue;}
    if(e[0]>thr&&faces<=maxFaces)break;
    hpop();
    let s=e[1],r=e[2];
    const sh=sharedOf(s,r);
    if(!sh.length)continue;
    const bd=sh.length===1;
    if(isB[s]&&isB[r]&&!bd)continue;
    if(isB[r]&&!isB[s]){const t=s;s=r;r=t;}
    const Nu=nbrs(s),Nv=nbrs(r);let common=0;for(const w of Nu)if(w!==r&&Nv.has(w))common++;
    if(common!==sh.length)continue;
    const b=best(s,r);if(!b)continue;
    const tx=b[1],ty=b[2],tz=b[3];
    // flip / degeneracy guard
    let ok=true;const shs=new Set(sh);
    const chk=v=>{for(const f of vf[v]){
      if(!alive(f)||shs.has(f))continue;
      const a=fv[3*f],bb=fv[3*f+1],c=fv[3*f+2];
      const l0=nrm(a,bb,c,n0);if(l0<1e-18)continue;
      const pt=w=>w===s||w===r?[tx,ty,tz]:[P[3*w],P[3*w+1],P[3*w+2]];
      const A=pt(a),B=pt(bb),C=pt(c);
      const ux=B[0]-A[0],uy=B[1]-A[1],uz=B[2]-A[2],vx=C[0]-A[0],vy=C[1]-A[1],vz=C[2]-A[2];
      const mx=uy*vz-uz*vy,my=uz*vx-ux*vz,mz=ux*vy-uy*vx,l1=Math.hypot(mx,my,mz);
      if(l1<1e-12*Math.max(1,l0)||(mx*n0[0]+my*n0[1]+mz*n0[2])/(l1*l0)<0.2){ok=false;return;}
    }};
    chk(s);if(ok)chk(r);
    if(!ok)continue;
    // apply
    for(const f of sh){fv[3*f]=-1;fv[3*f+1]=-1;fv[3*f+2]=-1;faces--;}
    for(const f of vf[r]){if(!alive(f))continue;for(let k=0;k<3;k++)if(fv[3*f+k]===r)fv[3*f+k]=s;vf[s].push(f);}
    vf[r]=[];vdead[r]=1;
    vf[s]=vf[s].filter(alive);
    P[3*s]=tx;P[3*s+1]=ty;P[3*s+2]=tz;
    for(let i=0;i<10;i++)Q[s*10+i]+=Q[r*10+i];
    isB[s]=isB[s]|isB[r];ver[s]++;
    for(const w of nbrs(s))pushEdge(s,w);
  }
  // compact
  const map=new Int32Array(V).fill(-1);let nv=0,nf=0;
  for(let f=0;f<F0;f++)if(alive(f)){nf++;for(let k=0;k<3;k++){const v=fv[3*f+k];if(map[v]<0)map[v]=nv++;}}
  const op=new Float64Array(nv*3),oi=new Uint32Array(nf*3);let q=0;
  for(let v=0;v<V;v++)if(map[v]>=0){op[3*map[v]]=P[3*v];op[3*map[v]+1]=P[3*v+1];op[3*map[v]+2]=P[3*v+2];}
  for(let f=0;f<F0;f++)if(alive(f)){for(let k=0;k<3;k++)oi[q++]=map[fv[3*f+k]];}
  return {pos:op,idx:oi};
}
// closed slab around an (outward-oriented) open surface: top = surface + push*n, bottom = surface - depth*n, side walls on the boundary.
function thickenSurface(pos,idx,push,depth){
  const V=pos.length/3,F=idx.length/3,N=new Float64Array(V*3);
  for(let f=0;f<F;f++){
    const a=idx[3*f],b=idx[3*f+1],c=idx[3*f+2];
    const ux=pos[3*b]-pos[3*a],uy=pos[3*b+1]-pos[3*a+1],uz=pos[3*b+2]-pos[3*a+2],vx=pos[3*c]-pos[3*a],vy=pos[3*c+1]-pos[3*a+1],vz=pos[3*c+2]-pos[3*a+2];
    const nx=uy*vz-uz*vy,ny=uz*vx-ux*vz,nz=ux*vy-uy*vx;   // area-weighted
    for(const v of [a,b,c]){N[3*v]+=nx;N[3*v+1]+=ny;N[3*v+2]+=nz;}
  }
  for(let v=0;v<V;v++){const l=Math.hypot(N[3*v],N[3*v+1],N[3*v+2])||1;N[3*v]/=l;N[3*v+1]/=l;N[3*v+2]/=l;}
  const out=new Float64Array(V*6);
  for(let v=0;v<V;v++)for(let a=0;a<3;a++){out[3*v+a]=pos[3*v+a]+N[3*v+a]*push;out[3*(V+v)+a]=pos[3*v+a]-N[3*v+a]*depth;}
  const tris=[];
  for(let f=0;f<F;f++){tris.push(idx[3*f],idx[3*f+1],idx[3*f+2]);tris.push(V+idx[3*f],V+idx[3*f+2],V+idx[3*f+1]);}
  const dir=new Set();
  for(let f=0;f<F;f++)for(let k=0;k<3;k++)dir.add(idx[3*f+k]*V+idx[3*f+(k+1)%3]);
  for(let f=0;f<F;f++)for(let k=0;k<3;k++){
    const a=idx[3*f+k],b=idx[3*f+(k+1)%3];
    if(dir.has(b*V+a))continue;                       // interior edge
    tris.push(b,a,V+a, b,V+a,V+b);                    // wall opposes the top face's directed edge a->b
  }
  return {pos:out,idx:Uint32Array.from(tris)};
}
function makeModifierMesh(pos,idx,keep,opts){
  const sub=extractSubmesh(pos,idx,keep);
  if(!sub.idx.length)return null;
  const dec=decimateMesh(sub.pos,sub.idx,opts.tol,opts.maxFaces,24);
  const slab=thickenSurface(dec.pos,dec.idx,opts.push,opts.depth);
  slab.srcFaces=sub.idx.length/3;slab.decFaces=dec.idx.length/3;
  return slab;
}
