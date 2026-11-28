(function(root){
 'use strict';
 const labels={'track-estimate':'Mapped track estimate','route-estimate':'Approximate route position',unavailable:'Location unverified'};
 const masks=new WeakMap();
 function insideBoundary(lat,lon,mask){
  if(!Number.isFinite(lat)||!Number.isFinite(lon)||!mask?.geometry)return false;
  let polygons=masks.get(mask);
  if(!polygons){const g=mask.geometry,coordinates=g.type==='MultiPolygon'?g.coordinates:g.type==='Polygon'?[g.coordinates]:[];
   polygons=coordinates.map(rings=>({rings,minX:Math.min(...rings[0].map(p=>p[0])),maxX:Math.max(...rings[0].map(p=>p[0])),minY:Math.min(...rings[0].map(p=>p[1])),maxY:Math.max(...rings[0].map(p=>p[1]))}));masks.set(mask,polygons);
  }
  function inRing(ring){let inside=false;for(let i=0,j=ring.length-1;i<ring.length;j=i++){
   const [x,y]=ring[i],[xj,yj]=ring[j];if((y>lat)!==(yj>lat)&&lon<(xj-x)*(lat-y)/(yj-y)+x)inside=!inside;
  }return inside;}
  return polygons.some(p=>lon>=p.minX&&lon<=p.maxX&&lat>=p.minY&&lat<=p.maxY&&inRing(p.rings[0])&&!p.rings.slice(1).some(inRing));
 }
 function resolve(train,data,mask=root.UK_OPERATIONAL_MASK){
  const key=train.td+':'+train.berth,p=data?.positions?.[key];
  if(!p||p.status==='unavailable'||!insideBoundary(p.lat,p.lon,mask))return {...train,lat:null,lon:null,positionStatus:'unavailable',positionLabel:labels.unavailable,positionReason:!mask?'Geographic validation unavailable':p?.status==='unavailable'?p.reason:!p?'Berth has no checked coordinate':'Outside UK coastal validation area'};
  return {...train,lat:p.lat,lon:p.lon,name:p.name||train.name,positionStatus:p.status,positionLabel:p.label||labels[p.status]||labels.unavailable,positionSource:p.source,positionReason:p.reason};
 }
 function canMap(t,mask=root.UK_OPERATIONAL_MASK){return t?.positionStatus!=='unavailable'&&insideBoundary(t?.lat,t?.lon,mask);}
 const api={resolve,canMap,insideBoundary};if(typeof module!=='undefined'&&module.exports)module.exports=api;else root.RailPosition=api;
})(typeof window!=='undefined'?window:globalThis);
