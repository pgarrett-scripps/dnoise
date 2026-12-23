// halo profile = extra points / intensity around a bright ion vs the same place ~30 s later when the ion is gone
use dnoise::{tsr::{FrameReader,MetadataReader,ConvertableDomain},frame::FlatFrame}; use rayon::prelude::*; use std::path::Path;
const D:i64=300; const B:i64=4; const NB:usize=(2*D/B) as usize+1;
struct S{off:Vec<usize>,t:Vec<u32>,i:Vec<u32>}
fn sorted(f:&FlatFrame)->S{let mut v:Vec<(u32,u32,u32)>=(0..f.len()).map(|k|(f.scan[k],f.tof[k],f.intensity[k])).collect();v.sort_unstable();let mut off=vec![0;f.num_scans+2];for x in &v{off[x.0 as usize+1]+=1}for k in 1..off.len(){off[k]+=off[k-1]}S{off,t:v.iter().map(|x|x.1).collect(),i:v.iter().map(|x|x.2).collect()}}
impl S{fn near(&self,s:i64,t:i64,ds:i64,dt:i64,mut g:impl FnMut(i64,i64,u32)){for u in (s-ds).max(0)..=(s+ds).min(self.off.len() as i64-2){let (a,b)=(self.off[u as usize],self.off[u as usize+1]);let st=a+self.t[a..b].partition_point(|&x|(x as i64)<t-dt);for j in st..b{if self.t[j] as i64>t+dt{break}g(u-s,self.t[j] as i64-t,self.i[j]);}}}
 fn max(&self,s:i64,t:i64,a:i64,b:i64)->u32{let mut m=0;self.near(s,t,a,b,|_,_,i|m=m.max(i));m}}
fn main(){let a:Vec<String>=std::env::args().collect();let input=Path::new(&a[2]);let np:usize=a[3].parse().unwrap();
 let mz=MetadataReader::new(input).unwrap().mz_converter;let rd=FrameReader::new(input).unwrap();let db=rusqlite::Connection::open_with_flags(input.join("analysis.tdf"),rusqlite::OpenFlags::SQLITE_OPEN_READ_ONLY).unwrap();
 let m:Vec<(usize,f64)>=db.prepare("select Id,Time from Frames where MsMsType=0 and NumPeaks>0 order by Id").unwrap().query_map([],|r|Ok((r.get::<_,i64>(0)? as usize-1,r.get(1)?))).unwrap().map(|x|x.unwrap()).collect();
 let n=m.len();let pairs:Vec<(usize,usize)>=(0..np).filter_map(|j|{let k=n/4+(2*j+1)*(n/2)/(2*np);let b=(k+1..n).find(|&b|m[b].1>=m[k].1+30.)?;Some((m[k].0,m[b].0))}).collect();
 // groups: 0 all, 1 low m/z, 2 high m/z, 3 parent 1k-3k, 4 3k-10k, 5 >10k ; per bin: excess intensity fraction, excess count
 let r=pairs.par_iter().map(|&(x,y)|{let (sa,sb)=(sorted(&FlatFrame::from_frame(&rd.get(x).unwrap())),sorted(&FlatFrame::from_frame(&rd.get(y).unwrap())));let mut o=vec![0f64;6*(2*NB+1)];let mut mask=vec![false;2*D as usize+1];
  for s in 0..sa.off.len()-1{for j in sa.off[s]..sa.off[s+1]{let (t,i)=(sa.t[j] as i64,sa.i[j]);if i<1000||sa.max(s as i64,t,2,3)>i||sb.max(s as i64,t,2,3) as f64>=0.1*i as f64{continue}
   let q=mz.convert(t as f64);mask.fill(false);for z in 1..=6{for k in [-2.,-1.,1.,2.,3.]{let d=(mz.invert(q+k*1.00336/z as f64)-t as f64).round() as i64;for e in d-6..=d+6{if e.abs()<=D{mask[(e+D) as usize]=true}}}}
   let gs=[0,if q<650.{1}else{2},if i<3000{3}else if i<10000{4}else{5}];for g in gs{o[g*(2*NB+1)+2*NB]+=1.}
   for (sg,f) in [(1.,&sa),(-1.,&sb)]{f.near(s as i64,t,2,D,|_,d,v|{if d.abs()<4||mask[(d+D) as usize]{return}let x=v as f64/i as f64;if x>=0.5{return}let b=((d+D+B/2)/B) as usize;for g in gs{o[g*(2*NB+1)+b]+=sg*x;o[g*(2*NB+1)+NB+b]+=sg;}});}}}o}).reduce(||vec![0f64;6*(2*NB+1)],|a,b|a.iter().zip(&b).map(|(x,y)|x+y).collect());
 for g in 0..6{let w=&r[g*(2*NB+1)..(g+1)*(2*NB+1)];let c=w[2*NB].max(1.);println!("{},{},{},{}",a[1],g,c,w[..2*NB].iter().map(|x|format!("{:.6}",x/c)).collect::<Vec<_>>().join(","));}
}
