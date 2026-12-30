// AllelePeak 1.2: fused equivalence-class expectation/likelihood kernels
// + OpenMP C++17 batch interval-overlap kernels for fast fragment collection.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>
#include <new>
#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C" __attribute__((visibility("default")))
#endif

API int ap_abi_version(){ return 2; }

API int ap_openmp(){
#ifdef _OPENMP
 return 1;
#else
 return 0;
#endif
}

// output may be null for likelihood-only evaluation. No process-global scratch.
API int ap_expect(int64_t nf,int64_t nr,const int64_t* ptr,const int64_t* idx,
 const double* weights,const double* counts,const double* single,
 const double* alpha,const double* inv_eff,int threads,double* output,double* ll){
 try{
  if(nf<1||nr<0||threads<1)return 1;
  int nt=std::max(1,std::min(threads,64));
#ifndef _OPENMP
  nt=1;
#endif
  std::vector<double> rate(nf);
  double pinned_ll=0;
  for(int64_t j=0;j<nf;++j){rate[j]=alpha[j]*inv_eff[j]; if(single[j])pinned_ll+=single[j]*std::log(std::max(rate[j],1e-300));}
  std::vector<double> accum(output?size_t(nt)*nf:0,0.0), partial(nt,0.0);
  std::vector<int> invalid(nt,0);
#ifdef _OPENMP
#pragma omp parallel num_threads(nt)
#endif
  {
   int tid=0,active=1;
#ifdef _OPENMP
   tid=omp_get_thread_num();active=omp_get_num_threads();
#endif
   int64_t begin=nr*tid/active,end=nr*(tid+1)/active;
   double local_ll=0;double* out=output?accum.data()+size_t(tid)*nf:nullptr;
   for(int64_t r=begin;r<end;++r){
    if(counts[r]==0)continue;
    double den=0;
    for(int64_t k=ptr[r];k<ptr[r+1];++k)den+=weights[k]*rate[idx[k]];
    if(!(den>0) || !std::isfinite(den)){invalid[tid]=1;continue;}
    local_ll+=counts[r]*std::log(den);
    if(out){
     for(int64_t k=ptr[r];k<ptr[r+1];++k)out[idx[k]]+=(weights[k]*rate[idx[k]]/den)*counts[r];
    }
   }
   partial[tid]=local_ll;
  }
  *ll=pinned_ll;for(int t=0;t<nt;++t){if(invalid[t])return 5;*ll+=partial[t];}
  if(output){for(int64_t j=0;j<nf;++j){double v=single[j];for(int t=0;t<nt;++t)v+=accum[size_t(t)*nf+j];output[j]=v;}}
  return std::isfinite(*ll)?0:2;
 }catch(const std::bad_alloc&){return 3;}catch(...){return 4;}
}

// Helper: test whether query [qs, qe) hits feature [fs, fe) under span (tn5_mode=0)
// or Tn5 cut-site (tn5_mode=1) overlap rules.
static inline bool interval_hits(int64_t qs, int64_t qe, int64_t fs, int64_t fe,
                                 int64_t min_overlap, int tn5_mode){
 if(tn5_mode){
  int64_t c1 = qs + 4;
  int64_t c2 = qe - 5;
  if(c1 >= qe) c1 = qe - 1;
  if(c2 < qs) c2 = qs;
  return (c1 >= fs && c1 < fe) || (c2 >= fs && c2 < fe);
 }
 int64_t lo = qs > fs ? qs : fs;
 int64_t hi = qe < fe ? qe : fe;
 return (hi - lo) >= min_overlap;
}

// Pass 1: count overlapping features for each query interval in a batch.
API int ap_batch_count(int64_t n_chrom, const int64_t* chrom_ptr,
 const int64_t* feat_start, const int64_t* feat_end, const int64_t* chrom_max_len,
 int64_t n_q, const int32_t* q_chrom, const int64_t* q_start, const int64_t* q_end,
 int64_t min_overlap, int tn5_mode, int threads, int64_t* out_counts){
 try{
  if(n_chrom<0 || n_q<0 || threads<1) return 1;
  int nt=std::max(1,std::min(threads,64));
#ifndef _OPENMP
  nt=1;
#endif
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
  for(int64_t i=0; i<n_q; ++i){
   int32_t c = q_chrom[i];
   if(c < 0 || c >= n_chrom){ out_counts[i] = 0; continue; }
   int64_t c0 = chrom_ptr[c], c1 = chrom_ptr[c+1];
   if(c0 >= c1){ out_counts[i] = 0; continue; }
   int64_t qs = q_start[i], qe = q_end[i];
   int64_t ml = chrom_max_len[c];
   const int64_t* s_beg = feat_start + c0;
   const int64_t* s_end = feat_start + c1;
   int64_t lo = std::lower_bound(s_beg, s_end, qs - ml) - s_beg;
   int64_t hi = std::lower_bound(s_beg, s_end, qe) - s_beg;
   int64_t cnt = 0;
   for(int64_t k = c0 + lo; k < c0 + hi; ++k){
    if(interval_hits(qs, qe, feat_start[k], feat_end[k], min_overlap, tn5_mode)) ++cnt;
   }
   out_counts[i] = cnt;
  }
  return 0;
 }catch(...){ return 4; }
}

// Pass 2: fill CSR feature IDs for each query interval using precomputed out_ptr offsets.
API int ap_batch_fill(int64_t n_chrom, const int64_t* chrom_ptr,
 const int64_t* feat_start, const int64_t* feat_end, const int64_t* feat_id,
 const int64_t* chrom_max_len, int64_t n_q, const int32_t* q_chrom,
 const int64_t* q_start, const int64_t* q_end, int64_t min_overlap, int tn5_mode,
 int threads, const int64_t* out_ptr, int64_t* out_hits){
 try{
  if(n_chrom<0 || n_q<0 || threads<1) return 1;
  int nt=std::max(1,std::min(threads,64));
#ifndef _OPENMP
  nt=1;
#endif
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
  for(int64_t i=0; i<n_q; ++i){
   int64_t pos = out_ptr[i];
   int64_t lim = out_ptr[i+1];
   if(pos >= lim) continue;
   int32_t c = q_chrom[i];
   if(c < 0 || c >= n_chrom) continue;
   int64_t c0 = chrom_ptr[c], c1 = chrom_ptr[c+1];
   int64_t qs = q_start[i], qe = q_end[i];
   int64_t ml = chrom_max_len[c];
   const int64_t* s_beg = feat_start + c0;
   const int64_t* s_end = feat_start + c1;
   int64_t lo = std::lower_bound(s_beg, s_end, qs - ml) - s_beg;
   int64_t hi = std::lower_bound(s_beg, s_end, qe) - s_beg;
   for(int64_t k = c0 + lo; k < c0 + hi; ++k){
    if(interval_hits(qs, qe, feat_start[k], feat_end[k], min_overlap, tn5_mode)){
     if(pos < lim) out_hits[pos++] = feat_id[k];
    }
   }
  }
  return 0;
 }catch(...){ return 4; }
}
