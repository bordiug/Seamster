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
  const minArea2=1e-14*diag*diag;
  const idxTmp=new Uint32Array(F0*3);
  let F=0;
  for(let f=0;f<F0;f++){
    const a=remap[3*f],b=remap[3*f+1],c=remap[3*f+2];
    if(a===b||b===c||a===c)continue;
    const ux=upos[b*3]-upos[a*3],uy=upos[b*3+1]-upos[a*3+1],uz=upos[b*3+2]-upos[a*3+2];
    const vx=upos[c*3]-upos[a*3],vy=upos[c*3+1]-upos[a*3+1],vz=upos[c*3+2]-upos[a*3+2];
    const nx=uy*vz-uz*vy,ny=uz*vx-ux*vz,nz=ux*vy-uy*vx;
    if(Math.hypot(nx,ny,nz)<=minArea2)continue;
    idxTmp[3*F]=a;idxTmp[3*F+1]=b;idxTmp[3*F+2]=c;F++;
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
  return {pos,idx,flipped,scale:diag,center:[cx,cy,cz],droppedFaces:F0-F};
}

/* ---------- topology ---------- */
function buildTopology(pos,idx){
  const V=pos.length/3,F=idx.length/3;
  const fn=new Float32Array(F*3),fa=new Float32Array(F),fc=new Float32Array(F*3);
  const vnA=new Float64Array(V*3);
  for(let f=0;f<F;f++){
    const ia=idx[3*f],ib=idx[3*f+1],ic=idx[3*f+2];
    const a=ia*3,b=ib*3,c=ic*3;
    const ux=pos[b]-pos[a],uy=pos[b+1]-pos[a+1],uz=pos[b+2]-pos[a+2];
    const vx=pos[c]-pos[a],vy=pos[c+1]-pos[a+1],vz=pos[c+2]-pos[a+2];
    const nx=uy*vz-uz*vy,ny=uz*vx-ux*vz,nz=ux*vy-uy*vx;
    const l=Math.hypot(nx,ny,nz)||1e-30;
    fa[f]=l*0.5;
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
  let E=0;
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
        if(ef1[e]<0){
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
  return {V,F,E,pos,idx,fn,fa,fc,vn,ea:eaE,eb:ebE,ef0:ef0E,ef1:ef1E,elen,faceEdge,nbr,nbrE,vstart,vlist,vedge};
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
  const {V,F,E,fn,fc,ef0,ef1,ea,eb}=topo;
  const cap=capDeg*Math.PI/180;
  const eN=new Float32Array(E),fN=new Float32Array(F),vN=new Float32Array(V);
  for(let e=0;e<E;e++){
    const f=ef0[e],g=ef1[e];if(g<0)continue;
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
function rayAny(B,ox,oy,oz,dx,dy,dz,tmax){
  const {bb,left,start,cnt,order,pos,idx}=B;
  const ix=1/(dx||1e-20),iy=1/(dy||1e-20),iz=1/(dz||1e-20);
  let sp=0;_bvhStack[sp++]=0;
  while(sp>0){
    const n=_bvhStack[--sp];
    if(!_slab(bb,n*6,ox,oy,oz,ix,iy,iz,tmax))continue;
    if(left[n]<0){
      const s=start[n],e=s+cnt[n];
      for(let i=s;i<e;i++){
        const t=rayTri(pos,idx,order[i],ox,oy,oz,dx,dy,dz);
        if(t<tmax)return true;
      }
    }else{_bvhStack[sp++]=left[n];_bvhStack[sp++]=left[n]+1;}
  }
  return false;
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

/* ---------- metric 3: ray-cast occlusion (cavity = fraction of blocked rays within radius) ---------- */
async function metricOcclusion(topo,bvh,radius,nrays,smoothIters,onProgress,isCancelled){
  const {V,pos,vn}=topo;
  const occ=new Float32Array(V);
  const rnd=mulberry32(1234);
  const golden=0.6180339887498949;
  const CH=3000;
  for(let v0=0;v0<V;v0+=CH){
    const v1=Math.min(V,v0+CH);
    for(let v=v0;v<v1;v++){
      const nx=vn[3*v],ny=vn[3*v+1],nz=vn[3*v+2];
      const px=pos[3*v]+nx*1e-4,py=pos[3*v+1]+ny*1e-4,pz=pos[3*v+2]+nz*1e-4;
      // tangent frame
      let ax=1,ay=0,az=0;
      if(Math.abs(nx)>0.9){ax=0;ay=1;}
      let tx=ny*az-nz*ay,ty=nz*ax-nx*az,tz=nx*ay-ny*ax;
      const tl=Math.hypot(tx,ty,tz)||1;tx/=tl;ty/=tl;tz/=tl;
      const bx=ny*tz-nz*ty,by=nz*tx-nx*tz,bz=nx*ty-ny*tx;
      const rot=rnd()*6.283185307179586;
      let hits=0;
      for(let i=0;i<nrays;i++){
        const u=(i+0.5)/nrays;
        const r=Math.sqrt(u),z=Math.sqrt(1-u);
        const phi=rot+6.283185307179586*i*golden;
        const cx=r*Math.cos(phi),cy=r*Math.sin(phi);
        const dx=tx*cx+bx*cy+nx*z,dy=ty*cx+by*cy+ny*z,dz=tz*cx+bz*cy+nz*z;
        if(rayAny(bvh,px,py,pz,dx,dy,dz,radius))hits++;
      }
      occ[v]=hits/nrays;
    }
    if(onProgress)onProgress(v1/V);
    await new Promise(r=>setTimeout(r,0));
    if(isCancelled&&isCancelled())return null;
  }
  const sm=smoothField(topo,occ,smoothIters);
  const ref=percentilePos(sm,0.98);
  const vN=new Float32Array(V);
  for(let v=0;v<V;v++)vN[v]=Math.min(1,sm[v]/ref);
  return {vN,eN:edgesFromVertexField(topo,vN),fN:null,ref};
}

/* ---------- segmentation: multi-source Dijkstra, crossing a cavity edge is expensive ---------- */
function segmentFaces(topo,eN,seedFaces,seedLabels,lambda,gamma,wall){
  const {F,nbr,nbrE,fc}=topo;
  const dist=new Float64Array(F).fill(Infinity);
  const lab=new Uint8Array(F).fill(255);
  const cap=3*F+seedFaces.length+8;
  const hk=new Float64Array(cap),hv=new Int32Array(cap);
  let hn=0;
  const push=(k,v)=>{let i=hn++;while(i>0){const p=(i-1)>>1;if(hk[p]<=k)break;hk[i]=hk[p];hv[i]=hv[p];i=p;}hk[i]=k;hv[i]=v;};
  for(let i=0;i<seedFaces.length;i++){
    const f=seedFaces[i];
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
      if(wall&&wall[nbrE[3*f+k]])continue;
      const w=eN[nbrE[3*f+k]];
      const pen=gamma===1?w:Math.pow(w,gamma);
      // barrier cost is ABSOLUTE (units of model diagonal), so it does not weaken on denser meshes
      const step=Math.hypot(fc[3*f]-fc[3*g],fc[3*f+1]-fc[3*g+1],fc[3*f+2]-fc[3*g+2])+lambda*pen;
      const nd=d+step;
      if(nd<dist[g]){dist[g]=nd;lab[g]=lab[f];push(nd,g);}
    }
  }
  return lab;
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
// from vertex `start` walk neighbours within `radius` (euclid, around point p) and return the one with the highest cavity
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
  const {E,fn,ef0,ef1}=topo;const cap=capDeg*Math.PI/180,eU=new Float32Array(E);
  for(let e=0;e<E;e++){
    const f=ef0[e],g=ef1[e];if(g<0)continue;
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
