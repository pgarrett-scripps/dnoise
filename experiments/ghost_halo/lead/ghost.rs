// halo profile = extra points / intensity around a bright ion vs the same place ~30 s later when the ion is gone
use dnoise::{tsr::{FrameReader,MetadataReader,ConvertableDomain},frame::FlatFrame}; use dnoise::{config::Config,RunContext}; use rayon::prelude::*; use std::path::Path;
const D:i64=300; const NB:usize=2*D as usize+1;
struct S{off:Vec<usize>,t:Vec<u32>,i:Vec<u32>}
fn sorted(f:&FlatFrame)->S{let mut v:Vec<(u32,u32,u32)>=(0..f.len()).map(|k|(f.scan[k],f.tof[k],f.intensity[k])).collect();v.sort_unstable();let mut off=vec![0;f.num_scans+2];for x in &v{off[x.0 as usize+1]+=1}for k in 1..off.len(){off[k]+=off[k-1]}S{off,t:v.iter().map(|x|x.1).collect(),i:v.iter().map(|x|x.2).collect()}}
impl S{fn near(&self,s:i64,t:i64,ds:i64,dt:i64,mut g:impl FnMut(i64,i64,u32)){for u in (s-ds).max(0)..=(s+ds).min(self.off.len() as i64-2){let (a,b)=(self.off[u as usize],self.off[u as usize+1]);let st=a+self.t[a..b].partition_point(|&x|(x as i64)<t-dt);for j in st..b{if self.t[j] as i64>t+dt{break}g(u-s,self.t[j] as i64-t,self.i[j]);}}}
 fn max(&self,s:i64,t:i64,a:i64,b:i64)->u32{let mut m=0;self.near(s,t,a,b,|_,_,i|m=m.max(i));m}}
fn main(){let a:Vec<String>=std::env::args().collect();let input=Path::new(&a[2]);let np:usize=a[3].parse().unwrap();
 let mz=MetadataReader::new(input).unwrap().mz_converter;let rd=FrameReader::new(input).unwrap();let db=rusqlite::Connection::open_with_flags(input.join("analysis.tdf"),rusqlite::OpenFlags::SQLITE_OPEN_READ_ONLY).unwrap();
 let m:Vec<(usize,f64)>=db.prepare("select Id,Time from Frames where MsMsType=0 and NumPeaks>0 order by Id").unwrap().query_map([],|r|Ok((r.get::<_,i64>(0)? as usize-1,r.get(1)?))).unwrap().map(|x|x.unwrap()).collect();
 let n=m.len();let pairs:Vec<(usize,usize)>=(0..np).filter_map(|j|{let k=n/4+(2*j+1)*(n/2)/(2*np);let b=(k+1..n).find(|&b|m[b].1>=m[k].1+30.)?;Some((m[k].0,m[b].0))}).collect();
 let r=Config::default().resolve(input).unwrap();let st=r.stages();let ctx=RunContext::open(input,&r.filter,&st).unwrap();
 // level 0 = raw frame, 1 = default output; groups: low / high m/z; parents >= 3000
 let res=pairs.par_iter().map(|&(x,y)|{let raw=|k:usize|FlatFrame::from_frame(&rd.get(k).unwrap());let out=|k:usize|{let d=ctx.process(k).unwrap();FlatFrame{frame_id:d.frame_id,num_scans:d.num_scans,scan:d.survivors.iter().map(|p|p.0).collect(),tof:d.survivors.iter().map(|p|p.1).collect(),intensity:d.survivors.iter().map(|p|p.2).collect()}};
  let (fo,go)=(out(x),out(y));let tot=fo.len() as f64;let lv=[(sorted(&raw(x)),sorted(&raw(y))),(sorted(&fo),sorted(&go))];let mut o=vec![0f64;4*NB+3];o[4*NB+2]=tot;let mut mask=vec![false;NB];
  let (sa,sb)=(&lv[1].0,&lv[0].1);
  for s in 0..sa.off.len()-1{for j in sa.off[s]..sa.off[s+1]{let (t,i)=(sa.t[j] as i64,sa.i[j]);if i<3000||sa.max(s as i64,t,2,3)>i||sb.max(s as i64,t,2,3) as f64>=0.1*i as f64{continue}
   let q=mz.convert(t as f64);let g=(q>=650.) as usize;o[4*NB+g]+=1.;mask.fill(false);for z in 1..=6{for k in [-2.,-1.,1.,2.,3.]{let d=(mz.invert(q+k*1.00336/z as f64)-t as f64).round() as i64;for e in d-4..=d+4{if e.abs()<=D{mask[(e+D) as usize]=true}}}}
   for (l,(u,v)) in lv.iter().enumerate(){for (sg,f) in [(1.,u),(-1.,v)]{f.near(s as i64,t,2,D,|_,d,w|{if d.abs()<4||mask[(d+D) as usize]||w as f64>=0.3*i as f64{return}o[(l*2+g)*NB+(d+D) as usize]+=sg;});}}}}o}).reduce(||vec![0f64;4*NB+3],|a,b|a.iter().zip(&b).map(|(x,y)|x+y).collect());
 let n=[res[4*NB].max(1.),res[4*NB+1].max(1.)];println!("== {} ions {} / {}  output points {}",a[1],n[0],n[1],res[4*NB+2]);
 let v=|l:usize,g:usize,d:i64|(d-1..=d+1).filter(|e|e.abs()<=D).map(|e|res[(l*2+g)*NB+(e+D) as usize]).sum::<f64>();
 let mut c:Vec<i64>=(-D+1..D).filter(|d|d.abs()>5).collect();c.sort_by(|&x,&y|(v(0,0,y)+v(0,1,y)).total_cmp(&(v(0,0,x)+v(0,1,x))));let mut pk:Vec<i64>=vec![];for d in c{if pk.iter().all(|p|(p-d).abs()>3){pk.push(d)}if pk.len()==8{break}}
 for d in pk{println!("  offset {:+4}: extra raw points per ion, m/z<650 {:6.2}  >650 {:6.2} | left after default {:6.2} {:6.2}",d,v(0,0,d)/n[0],v(0,1,d)/n[1],v(1,0,d)/n[0],v(1,1,d)/n[1]);}
 for l in 0..2{let q=|a:i64,b:i64|(0..NB as i64).filter(|x|{let d=(x-D).abs();d>=a&&d<b}).map(|x|res[l*2*NB+x as usize]+res[(l*2+1)*NB+x as usize]).sum::<f64>();println!("  {}: extra points within 80: {:.0}, 80 to 300: {:.0}",["raw","default output"][l],q(4,81),q(81,301));}
}
