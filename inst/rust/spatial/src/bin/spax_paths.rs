// Process_GRN + Aggr_XT_results semantics, with cellwise and aggregate outputs.
use spax_spatial::corpus::load_corpus;
use spax_spatial::io::CsvWriter;
use spax_spatial::Args;
use std::collections::{BTreeMap,BTreeSet};

struct PathRow { lr:usize, tf:String, ann:String, weight:f64, active:usize }
fn main(){
 let a=Args::parse();let c=load_corpus(&a.get("rust-all",""),&a.get("inputs",""));
 let out=a.get("out","outputs/paths");std::fs::create_dir_all(&out).unwrap();
 let rel=a.f64("beta-thres",0.005);let cutoff=a.f64("ccc-thres",1e-4);
 assert!(rel.is_finite()&&rel>=0.0&&cutoff.is_finite()&&cutoff>=0.0);
 let max=c.beta.iter().filter(|b|b.is_finite()).map(|b|b.abs()).fold(0.0,f64::max);
 let theta=rel*max;let mut canonical=BTreeMap::new();
 for(l,name)in c.lr.iter().enumerate(){
  if let Some(&old)=canonical.get(name){
   assert!((0..c.n).all(|i|c.v[i*c.nlr+old]==c.v[i*c.nlr+l]),"Nonidentical duplicate LR");
  }else{canonical.insert(name.clone(),l);}
 }
 let mut edges:BTreeMap<(String,String),Vec<usize>>=BTreeMap::new();
 for(e,(rec,tf))in c.edges.iter().enumerate(){edges.entry((rec.clone(),tf.clone())).or_default().push(e);}
 let mut cellwise=if a.has("cellwise"){
  let mut f=CsvWriter::new(&format!("{out}/cell_paths.csv"));
  f.row(&["Cell","Ligand","Receptor","TF","Value","beta","Weight"]);Some(f)
 }else{None};
 let mut rows=Vec::new();let mut regional=Vec::new();let mut invalid=0usize;
 let mut strength=CsvWriter::new(&format!("{out}/LR_strength.csv"));
 strength.row(&["lr","pathway","total_CCC"]);
 for &l in canonical.values(){
  strength.row(&[c.lr[l].clone(),c.lr_path[l].clone(),(0..c.n).map(|i|c.v[i*c.nlr+l]).sum::<f64>().to_string()]);
  let ligand=c.lr[l].split('=').next().unwrap();let rec=&c.lr_rec[l];
  for((_,tf),es)in edges.iter().filter(|((r,_),_)|r==rec){
   let mut weights=vec![0.0;c.n];
   for i in 0..c.n{
    let v=c.v[i*c.nlr+l];if v<=cutoff{continue;}
    let mut seen=BTreeSet::new();
    for &e in es{
     let b=c.beta[e*c.n+i];if !b.is_finite(){invalid+=1;continue;}
     if b.abs()<theta{continue;}
     let bits=if b==0.0{0}else{b.to_bits()};if !seen.insert(bits){continue;}
     let w=(v*b).abs();weights[i]+=w;
     if let Some(ref mut f)=cellwise{f.row(&[c.meta.cells[i].clone(),ligand.into(),rec.clone(),tf.clone(),v.to_string(),b.to_string(),w.to_string()]);}
    }
   }
   let total=weights.iter().sum::<f64>();if total<=0.0{continue;}
   rows.push(PathRow{lr:l,tf:tf.clone(),ann:"all".into(),weight:total,active:weights.iter().filter(|w|**w>0.0).count()});
   let mut groups:BTreeMap<String,(f64,usize)>=BTreeMap::new();
   for(i,w)in weights.iter().enumerate(){let g=groups.entry(c.meta.ann[i].clone()).or_default();g.0+=w;g.1+=usize::from(*w>0.0);}
   for(ann,(weight,active))in groups{if weight>0.0{regional.push(PathRow{lr:l,tf:tf.clone(),ann,weight,active});}}
  }
 }
 for(name,data)in [("all_TF_paths.csv",&rows),("annotation_TF_paths.csv",&regional)]{
  let mut tfden:BTreeMap<(String,String),f64>=BTreeMap::new();let mut lrden:BTreeMap<(String,usize),f64>=BTreeMap::new();let mut ligden:BTreeMap<(String,String),f64>=BTreeMap::new();
  for r in data{*tfden.entry((r.ann.clone(),r.tf.clone())).or_default()+=r.weight;*lrden.entry((r.ann.clone(),r.lr)).or_default()+=r.weight;*ligden.entry((r.ann.clone(),c.lr[r.lr].split('=').next().unwrap().into())).or_default()+=r.weight;}
  let mut f=CsvWriter::new(&format!("{out}/{name}"));f.row(&["annotation","lr","ligand","receptor","tf","pathway","weight","n_active","fidelity","specificity_lr","specificity_ligand"]);
  for r in data{let lig=c.lr[r.lr].split('=').next().unwrap().to_string();f.row(&[r.ann.clone(),c.lr[r.lr].clone(),lig.clone(),c.lr_rec[r.lr].clone(),r.tf.clone(),c.lr_path[r.lr].clone(),r.weight.to_string(),r.active.to_string(),(r.weight/tfden[&(r.ann.clone(),r.tf.clone())]).to_string(),(r.weight/lrden[&(r.ann.clone(),r.lr)]).to_string(),(r.weight/ligden[&(r.ann.clone(),lig)]).to_string()]);}
 }
 let mut config=CsvWriter::new(&format!("{out}/configuration.csv"));config.row(&["key","value"]);
 config.row(&["beta_relative_threshold",&rel.to_string()]);config.row(&["ccc_threshold",&cutoff.to_string()]);config.row(&["excluded_nonfinite_beta_entries",&invalid.to_string()]);
 println!("PATHS_DONE paths={} cellwise={}",rows.len(),cellwise.is_some());
}
