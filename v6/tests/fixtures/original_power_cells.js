// Frozen renderer reference copied from the original VirtualTissue player.
function powerCells(cells){
  const n=cells.length;let maxR=0;for(const c of cells)maxR=Math.max(maxR,c.r);
  const size=maxR*2,grid=new Map();
  cells.forEach((c,i)=>{const key=Math.floor(c.x/size)+","+Math.floor(c.y/size);(grid.get(key)||grid.set(key,[]).get(key)).push(i);});
  const polys=new Array(n);
  for(let i=0;i<n;i++){
    const c=cells[i],x=c.x,y=c.y,r=c.r,bx=Math.floor(x/size),by=Math.floor(y/size);
    let poly=[];for(let k=0;k<40;k++)poly.push([x+r*Math.cos(k*Math.PI/20),y+r*Math.sin(k*Math.PI/20)]);
    for(let u=-1;u<=1;u++)for(let v=-1;v<=1;v++){const list=grid.get((bx+u)+","+(by+v));if(!list)continue;
      for(const j of list){if(i===j||!poly.length)continue;const d=cells[j],dx=d.x-x,dy=d.y-y,d2=dx*dx+dy*dy;
        if(d2>(r+d.r)**2)continue;if(d2<1e-12){if(d.r>r||j<i)poly=[];continue;}
        const lim=(d2+r*r-d.r*d.r)/2,val=p=>dx*(p[0]-x)+dy*(p[1]-y)-lim,clip=[];
        let a=poly[poly.length-1],va=val(a);
        for(const b of poly){const vb=val(b);if((va<=0)!==(vb<=0)){const q=va/(va-vb);clip.push([a[0]+q*(b[0]-a[0]),a[1]+q*(b[1]-a[1])]);}if(vb<=0)clip.push(b);a=b;va=vb;}
        poly=clip;}}
    polys[i]=poly;
  }
  return polys;
}
