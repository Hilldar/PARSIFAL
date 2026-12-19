#include <algorithm>
#include <omp.h>
#include "Resistive/Resistive.h"
using namespace std;
namespace PARSIFAL2{
  Resistive::Resistive(int setup,Geometry* geo, Readout* read):
    PrintInfo(true),
    PrintNTuple(true),
    Setup(setup),
    geometry(geo),
    readout(read)
  {
    r = new TRandom3(SEED ? SEED + 505 : 0);
    skip_resistive = NO_Resistive;

    sigma_res_diff=0.35; // used only in legacy smearing mode

    if(Get_Setup()==0){
      //triple-GEM setup has no resistive layer
      skip_resistive = true;
    }

    if(Get_Setup()!=0 && Get_Setup()!=1){
      cout<<"<>-<>  <>-<>  <>-<>  <>-<>  <>-<>"<<endl;
      cout<<"<>-<>      Resistive        <>-<>"<<endl;
      cout<<"<>-<>  Check the setup ID   <>-<>"<<endl;
      cout<<"<>-<>  <>-<>  <>-<>  <>-<>  <>-<>"<<endl;
    }
    if(Get_PrintInfo()){
      cout<<"----     New Resistive         ----"<<endl;
      cout<<"Setup configuration              : "<<Get_Setup()<<endl;
      cout<<"----------------------"<<endl;
    }
  };

  std::vector<double> Resistive::BuildRieglerKernelTable(double pitch, int n_strip_max, int max_dt, int n_sub) const {
    // Exact quasi-static multilayer Fourier integral (W. Riegler, JINST 11 (2016) P11002):
    //   grounded strip plane at z = 0, insulator (d1, eps1) in (0, d1),
    //   resistive DLC sheet (R_sq) at z = d1, gas gap (d2, eps2) in (d1, d1 + d2),
    //   source charge at height h_q above DLC and sub-strip offset dx_m in (-p/2, +p/2).
    const int n_steps = 2 * n_strip_max + 1;
    const int n_rows  = n_steps * n_sub;
    std::vector<double> tbl(static_cast<size_t>(n_rows) * max_dt, 0.0);
    if(pitch <= 0.0 || n_sub < 1) return tbl;

    // Permittivity of free space in [ns / (Ohm * mm)] so omega(k) has units [1/ns]
    constexpr double eps0 = 8.854187817e-6;
    const double d1   = std::max(1e-4, Resistive_d1_mm);
    // When Enable_FE_Coupling is active (R3), the AC-grounded upper electrode is the perforated
    // Top-Cu plane (d2 = Resistive_d2_mm ~ 50 um, eps_r2 ~ 2.86) instead of the 6 mm drift cathode.
    const double d2   = Enable_FE_Coupling
                          ? std::max(1e-4, Resistive_d2_mm)
                          : std::max(0.1, geometry ? geometry->Get_DriftGap() : 6.0);
    const double hq_raw = (Enable_FE_Coupling && Resistive_hq_mm >= 0.9 * d2)
                            ? (0.4 * d2)
                            : Resistive_hq_mm;
    const double hq   = std::clamp(hq_raw, 0.0, 0.99 * d2);
    const double eps1 = Resistive_eps_r1 * eps0;
    const double eps2 = (Enable_FE_Coupling ? std::max(1.0, Resistive_eps_r2) : 1.0) * eps0;
    const double c1   = eps1 / d1; // insulator capacitance per unit area [ns / (Ohm * mm^2)]
    const double R_sq = std::max(1e-6, Resistive_sq_MOhm) * 1e6;
    // 3D FR4 substrate gap-underpass correction (active when --fe-coupling 1):
    // open inter-strip gaps reduce effective DLC capacitance by (1 - 0.37 * (1 - w/p)).
    const double w_mm   = Get_Effective_Strip_Width_mm(pitch);
    const double g_frac = std::clamp(1.0 - w_mm / pitch, 0.0, 0.95);
    const double f_cdlc = (Enable_FE_Coupling && Enable_FR4_Underpass)
                            ? std::max(0.25, 1.0 - 0.37 * g_frac)
                            : 1.0;
    const double R_sq_eff = R_sq * f_cdlc;

    // Three-segment non-uniform k grid covering slow diffusive modes (k -> 0) and prompt peak (large k).
    // Adapt segment 2 and 3 step sizes to stay safely below Nyquist (dk <= pi / (2.5 * x_max)) for wide pitch / low R_sq.
    const double x_max_mm = (static_cast<double>(n_strip_max) + 0.5) * pitch;
    const double dk_nyq = (x_max_mm > 0.0) ? (TMath::Pi() / (2.5 * x_max_mm)) : 0.46;
    const int n_seg2_req = static_cast<int>(std::ceil((20.0 - 2.0) / dk_nyq)) + 1;
    const int n_seg2 = std::clamp(std::max(600, n_seg2_req), 600, 2000);
    const int n_seg3_req = static_cast<int>(std::ceil((250.0 - 20.0) / dk_nyq)) + 1;
    const int n_seg3 = std::clamp(std::max(500, n_seg3_req), 500, 8000);
    std::vector<double> k_grid;
    k_grid.reserve(static_cast<size_t>(500 + n_seg2 + n_seg3));
    auto append_lin = [&](double a, double b, int n, bool skip_first) {
      for(int i = skip_first ? 1 : 0; i < n; i++) {
        k_grid.push_back(a + (b - a) * static_cast<double>(i) / static_cast<double>(n - 1));
      }
    };
    append_lin(1e-4,   2.0,  500, false);
    append_lin(2.0,   20.0,  n_seg2, true);
    append_lin(20.0, 250.0,  n_seg3, true);
    const size_t nk = k_grid.size();

    // Trapezoidal quadrature weights dk
    std::vector<double> dk(nk, 0.0);
    dk[0] = 0.5 * (k_grid[1] - k_grid[0]);
    for(size_t i = 1; i + 1 < nk; i++) dk[i] = 0.5 * (k_grid[i + 1] - k_grid[i - 1]);
    dk[nk - 1] = 0.5 * (k_grid[nk - 1] - k_grid[nk - 2]);

    // Precompute mode relaxation rate omega(k) [1/ns] and normalized prompt spectrum P_norm(k)
    const double P0 = (c1 / (c1 + eps2 / d2)) * (1.0 - hq / d2);
    std::vector<double> step_decay(nk, 1.0);
    std::vector<double> p_norm_dk(nk, 0.0);
    for(size_t i = 0; i < nk; i++) {
      const double k = k_grid[i];
      const double kd1 = k * d1;
      const double kd2 = k * d2;
      const double coth1 = (kd1 < 20.0) ? (std::cosh(kd1) / std::sinh(kd1)) : 1.0;
      const double coth2 = (kd2 < 20.0) ? (std::cosh(kd2) / std::sinh(kd2)) : 1.0;
      const double inv_sinh1 = (kd1 < 40.0) ? (1.0 / std::sinh(kd1)) : 0.0;
      const double gas_num = std::exp(-k * hq) * (1.0 - std::exp(-2.0 * k * (d2 - hq)));
      const double gas_den = (kd2 < 1e-6) ? (2.0 * kd2) : (1.0 - std::exp(-2.0 * kd2));
      const double denom = eps1 * coth1 + eps2 * coth2;
      const double omega = k / (R_sq_eff * denom);
      step_decay[i] = std::exp(-omega);
      const double Pk = (eps1 * inv_sinh1 / denom) * (gas_num / gas_den);
      p_norm_dk[i] = (Pk / P0) * dk[i] / TMath::Pi();
    }

    // Build list of unique (signed_step, sub_bin) rows exploiting exact mirror symmetry:
    //   K(-step, n_sub - 1 - m, dt) == K(+step, m, dt)
    struct RowTask { int row; int mirror; double xL; double xR; };
    std::vector<RowTask> tasks;
    tasks.reserve(static_cast<size_t>((n_rows + 1) / 2));
    for(int s_idx = 0; s_idx < n_steps; s_idx++) {
      const int signed_step = s_idx - n_strip_max;
      const int s_mir = n_steps - 1 - s_idx;
      for(int m = 0; m < n_sub; m++) {
        const int row = s_idx * n_sub + m;
        const int m_mir = n_sub - 1 - m;
        const int mirror = s_mir * n_sub + m_mir;
        if(row > mirror) continue;
        const double dx_m = ((static_cast<double>(m) + 0.5) / static_cast<double>(n_sub) - 0.5) * pitch;
        const double xL = (-0.5 + signed_step) * pitch - dx_m;
        const double xR = ( 0.5 + signed_step) * pitch - dx_m;
        tasks.push_back({row, mirror, xL, xR});
      }
    }

    // Evaluate K(signed_step, m, dt) in parallel across unique rows using exact multiplicative recurrence
    const int n_tasks = static_cast<int>(tasks.size());
    #pragma omp parallel for schedule(static)
    for(int ti = 0; ti < n_tasks; ti++) {
      const RowTask& task = tasks[ti];
      std::vector<double> sw(nk, 0.0);
      std::vector<double> e_cur(nk, 1.0);
      for(size_t i = 0; i < nk; i++) {
        const double k = k_grid[i];
        sw[i] = p_norm_dk[i] * (std::sin(k * task.xR) - std::sin(k * task.xL)) / k;
      }
      double* dst_row = &tbl[static_cast<size_t>(task.row) * max_dt];
      double* dst_mir = (task.mirror != task.row) ? &tbl[static_cast<size_t>(task.mirror) * max_dt] : nullptr;
      for(int dt = 0; dt < max_dt; dt++) {
        double acc = 0.0;
        for(size_t i = 0; i < nk; i++) {
          acc += sw[i] * e_cur[i];
          e_cur[i] *= step_decay[i];
        }
        dst_row[dt] = acc;
        if(dst_mir) dst_mir[dt] = acc;
      }
    }

    // 3D Elmer FR4 substrate gap-underpass weighting tail scaled by (1 - w/p)^2:
    // calibrated to R0(a) 3D perforated Top-Cu Elmer at p=0.40 mm, w=0.15 mm (g_frac=0.625)
    // and vanishing cleanly at wide pitch (p=1.2-1.6 mm, w/p=0.83-0.88).
    if(Enable_FE_Coupling && Enable_FR4_Underpass && n_strip_max >= 4){
      const double scale = std::clamp((g_frac / 0.625) * (g_frac / 0.625), 0.0, 1.5);
      if(scale > 1e-6){
        constexpr int kMaxU = 4;
        const double u_wing[kMaxU + 1] = {
          0.0,
          0.0022 * scale,
          0.0093 * scale,
          0.0053 * scale,
          0.0030 * scale
        };
        const double u0 = 1.0 - 2.0 * (u_wing[1] + u_wing[2] + u_wing[3] + u_wing[4]);
        std::vector<double> tbl_out(tbl.size(), 0.0);
        #pragma omp parallel for schedule(static)
        for(int s_idx = 0; s_idx < n_steps; s_idx++){
          for(int m = 0; m < n_sub; m++){
            const int dst_row = s_idx * n_sub + m;
            double* dst = &tbl_out[static_cast<size_t>(dst_row) * max_dt];
            const double* src0 = &tbl[static_cast<size_t>(dst_row) * max_dt];
            for(int dt = 0; dt < max_dt; dt++) dst[dt] = u0 * src0[dt];
            for(int d = 1; d <= kMaxU; d++){
              const double wd = u_wing[d];
              if(s_idx - d >= 0){
                const double* srcL = &tbl[static_cast<size_t>((s_idx - d) * n_sub + m) * max_dt];
                for(int dt = 0; dt < max_dt; dt++) dst[dt] += wd * srcL[dt];
              }
              if(s_idx + d < n_steps){
                const double* srcR = &tbl[static_cast<size_t>((s_idx + d) * n_sub + m) * max_dt];
                for(int dt = 0; dt < max_dt; dt++) dst[dt] += wd * srcR[dt];
              }
            }
          }
        }
        tbl.swap(tbl_out);
      }
    }
    return tbl;
  }

  void Resistive::Resist(){
    const int n_ch = readout->Get_N_Channels();
    if(skip_resistive) {
      #pragma omp parallel for
      for(int ich = 0; ich < n_ch; ich++){
        ElectronicChannel* ch = readout->Get_Channel(ich);
        Waveform* h_raw = ch->Get_Histo_raw();
        if(h_raw->GetMaximum() == 0) continue;
        const double* __restrict__ raw_arr = h_raw->GetArray();
        double* __restrict__ cur_buf_arr = ch->Get_Histo_cur_buffer()->GetArray();
        const int ch_type = ch->Get_Type();
        if(!NO_Ion_Tail && (ch_type == Xview || ch_type == Yview)){
          std::vector<double> tmp(n_ns + 1, 0.0);
          for(int it = 1; it <= n_ns; it++) tmp[it] = raw_arr[it];
          readout->Apply_Ion_Tail(tmp.data(), n_ns);
          for(int it = 1; it <= n_ns; it++){
            cur_buf_arr[it + n_ns_buffer] += tmp[it];
          }
        } else {
          for(int it = 1; it <= n_ns; it++) {
            cur_buf_arr[it + n_ns_buffer] += raw_arr[it];
          }
        }
      }
    }
    else{
      // Precompute exact Riegler (2016) multilayer charge-sharing kernel K(signed_step, sub_bin, dt) once per run
      const int max_dt = n_ns;
      const int n_sub = Get_Effective_SubStrip_Bins();
      double pitch_x = 0.0, pitch_y = 0.0;
      for(int ich = 0; ich < n_ch; ich++){
        int t = readout->Get_Channel(ich)->Get_Type();
        if(t == Xview && pitch_x == 0.0) pitch_x = readout->Get_Channel(ich)->Get_Pitch();
        if(t == Yview && pitch_y == 0.0) pitch_y = readout->Get_Channel(ich)->Get_Pitch();
      }
      // Adaptive neighbor strip half-width: keeps 7 strips for standard DLC (R_sq >= 35 MOhm/sq),
      // expands automatically at low R_sq / small pitch to avoid charge truncation.
      constexpr double eps0 = 8.854187817e-6;
      const double cur_d1 = std::max(1e-4, Resistive_d1_mm);
      const double cur_d2 = Enable_FE_Coupling
                              ? std::max(1e-4, Resistive_d2_mm)
                              : std::max(0.1, geometry ? geometry->Get_DriftGap() : 6.0);
      const double cur_eps2 = Enable_FE_Coupling ? std::max(1.0, Resistive_eps_r2) : 1.0;
      const double cur_rsq = std::max(1e-6, Resistive_sq_MOhm);
      const double cur_eps = Resistive_eps_r1;
      const double cur_hq = Resistive_hq_mm;
      const double min_pitch = (pitch_x > 0.0 && pitch_y > 0.0) ? std::min(pitch_x, pitch_y)
                             : (pitch_x > 0.0 ? pitch_x : pitch_y);
      const double g_frac_min = (min_pitch > 0.0)
                                  ? std::clamp(1.0 - Get_Effective_Strip_Width_mm(min_pitch) / min_pitch, 0.0, 0.95)
                                  : 0.0;
      const double f_cdlc_min = (Enable_FE_Coupling && Enable_FR4_Underpass)
                                  ? std::max(0.25, 1.0 - 0.37 * g_frac_min)
                                  : 1.0;
      const double c_dlc = f_cdlc_min * ((cur_eps * eps0) / cur_d1 + (cur_eps2 * eps0) / cur_d2);
      const double sigma_max_mm = std::sqrt(2.0 * static_cast<double>(max_dt) / (cur_rsq * 1e6 * c_dlc));
      int n_strip_resistive = 7;
      if(min_pitch > 0.0){
        const int needed = static_cast<int>(std::ceil((4.5 * sigma_max_mm) / min_pitch)) + 2;
        n_strip_resistive = std::clamp(std::max(7, needed), 7, std::max(7, n_ch - 1));
      }

      if(!kernel_cache_valid || pitch_x != cached_pitch_x || pitch_y != cached_pitch_y ||
         n_sub != cached_n_sub || n_strip_resistive != cached_n_strip ||
         cur_rsq != cached_rsq || cur_d1 != cached_d1 || cur_eps != cached_eps_r1 ||
         cur_hq != cached_hq || cur_d2 != cached_d2 || cur_eps2 != cached_eps_r2 ||
         Enable_FE_Coupling != cached_fe_coupling || Enable_FR4_Underpass != cached_fr4_underpass){
        cached_kernel_x = BuildRieglerKernelTable(pitch_x, n_strip_resistive, max_dt, n_sub);
        cached_kernel_y = BuildRieglerKernelTable(pitch_y, n_strip_resistive, max_dt, n_sub);
        cached_pitch_x = pitch_x;
        cached_pitch_y = pitch_y;
        cached_n_sub = n_sub;
        cached_n_strip = n_strip_resistive;
        cached_rsq = cur_rsq;
        cached_d1 = cur_d1;
        cached_eps_r1 = cur_eps;
        cached_hq = cur_hq;
        cached_d2 = cur_d2;
        cached_eps_r2 = cur_eps2;
        cached_fe_coupling = Enable_FE_Coupling;
        cached_fr4_underpass = Enable_FR4_Underpass;
        kernel_cache_valid = true;
      }
      const std::vector<double>& kernel_x = cached_kernel_x;
      const std::vector<double>& kernel_y = cached_kernel_y;

      // Parallelize over destination channel jch so each thread writes only to its own waveform
      #pragma omp parallel for schedule(dynamic)
      for(int jch = 0; jch < n_ch; jch++){
        Waveform* h_res_j = readout->Get_Channel(jch)->Get_Histo_res();
        double* __restrict__ res_arr = h_res_j->GetArray();
        int type_j = readout->Get_Channel(jch)->Get_Type();
        const double* kernel_tbl = (type_j == Yview && !kernel_y.empty()) ? kernel_y.data() : kernel_x.data();
        const double expected_pitch = (type_j == Yview) ? pitch_y : pitch_x;
        int ich_min = std::max(0, jch - n_strip_resistive);
        int ich_max = std::min(n_ch - 1, jch + n_strip_resistive);
        // Loop over neighboring source channels symmetrically
        for(int ich = ich_min; ich <= ich_max; ich++){
          ElectronicChannel* src_ch = readout->Get_Channel(ich);
          if(src_ch->Get_Type() != type_j) continue;
          Waveform* h_raw_i = src_ch->Get_Histo_raw();
          if(h_raw_i->GetMaximum() == 0) continue;
          const int signed_step = jch - ich;
          const int s_idx = signed_step + n_strip_resistive;
          const double pitch = src_ch->Get_Pitch();
          const uint32_t sub_mask = src_ch->Get_SubActiveMask();
          if(pitch == expected_pitch && pitch > 0.0){
            if(n_sub > 1 && sub_mask != 0u && src_ch->Get_N_SubBins() == n_sub){
              // Convolve each active sub-strip bin with its exact offset Riegler/resistive kernel
              for(int m = 0; m < n_sub; m++){
                if((sub_mask & (1u << m)) == 0u) continue;
                const double* __restrict__ raw_sub = src_ch->Get_Histo_raw_sub(m)->GetArray();
                const double* __restrict__ k_row = &kernel_tbl[static_cast<size_t>(s_idx * n_sub + m) * max_dt];
                for(int it = 1; it <= n_ns; it++) {
                  const double raw_charge = raw_sub[it];
                  if(raw_charge == 0.0) continue;
                  for(int jt = it; jt <= n_ns; jt++) {
                    res_arr[jt] += raw_charge * k_row[jt - it];
                  }
                }
              }
            } else {
              // Strip-centered fallback (n_sub == 1 or legacy Fill_Time without sub-strip info)
              const double* __restrict__ raw_arr = h_raw_i->GetArray();
              const int m_center = n_sub / 2;
              const double* __restrict__ k_row = &kernel_tbl[static_cast<size_t>(s_idx * n_sub + m_center) * max_dt];
              for(int it = 1; it <= n_ns; it++) {
                const double raw_charge = raw_arr[it];
                if(raw_charge == 0.0) continue;
                for(int jt = it; jt <= n_ns; jt++) {
                  res_arr[jt] += raw_charge * k_row[jt - it];
                }
              }
            }
          } else if(pitch > 0.0) {
            // Fallback for non-uniform pitch within the same view: evaluate exact Riegler kernel on the fly
            const std::vector<double> local_tbl = BuildRieglerKernelTable(pitch, n_strip_resistive, max_dt, 1);
            const double* __restrict__ raw_arr = h_raw_i->GetArray();
            const double* __restrict__ k_row = &local_tbl[static_cast<size_t>(s_idx) * max_dt];
            for(int it = 1; it <= n_ns; it++) {
              const double raw_charge = raw_arr[it];
              if(raw_charge == 0.0) continue;
              for(int jt = it; jt <= n_ns; jt++) {
                res_arr[jt] += raw_charge * k_row[jt - it];
              }
            }
          }
        }
      }
      // Apply commuted O(N) ion-tail filter and fill resistive current waveform
      #pragma omp parallel for
      for(int ich = 0; ich < n_ch; ich++){
        ElectronicChannel* ch = readout->Get_Channel(ich);
        Waveform* h_res = ch->Get_Histo_res();
        if(h_res->GetMaximum() == 0) continue;
        double* __restrict__ res_arr = h_res->GetArray();
        const int ch_type = ch->Get_Type();
        if(!NO_Ion_Tail && (ch_type == Xview || ch_type == Yview)){
          readout->Apply_Ion_Tail(res_arr, n_ns);
        }
        double* __restrict__ cur_buf_arr = ch->Get_Histo_cur_buffer()->GetArray();
        for(int it = 1; it <= n_ns; it++) {
          cur_buf_arr[it + n_ns_buffer] += res_arr[it] - res_arr[it - 1];
        }
      }
      // Optional charge-conserving nearest-neighbor inter-strip capacitive crosstalk
      if(Capacitive_Crosstalk > 0.0){
        const double c_xt = Capacitive_Crosstalk;
        std::vector<int> active_chs;
        std::vector<std::vector<double>> cur_snap;
        active_chs.reserve(16);
        for(int ich = 0; ich < n_ch; ich++){
          ElectronicChannel* ch = readout->Get_Channel(ich);
          const int ctype = ch->Get_Type();
          if(ctype != Xview && ctype != Yview) continue;
          if(ch->Get_Histo_res()->GetMaximum() == 0) continue;
          const double* arr = ch->Get_Histo_cur_buffer()->GetArray();
          active_chs.push_back(ich);
          cur_snap.emplace_back(arr + 1 + n_ns_buffer, arr + 1 + n_ns_buffer + n_ns);
        }
        for(size_t k = 0; k < active_chs.size(); k++){
          const int ich = active_chs[k];
          const int ctype = readout->Get_Channel(ich)->Get_Type();
          const double* src = cur_snap[k].data();
          double* dst_self = readout->Get_Channel(ich)->Get_Histo_cur_buffer()->GetArray();
          int n_nbr = 0;
          if(ich - 1 >= 0 && readout->Get_Channel(ich - 1)->Get_Type() == ctype){
            double* dst_l = readout->Get_Channel(ich - 1)->Get_Histo_cur_buffer()->GetArray();
            for(int it = 1; it <= n_ns; it++) dst_l[it + n_ns_buffer] += c_xt * src[it - 1];
            ++n_nbr;
          }
          if(ich + 1 < n_ch && readout->Get_Channel(ich + 1)->Get_Type() == ctype){
            double* dst_r = readout->Get_Channel(ich + 1)->Get_Histo_cur_buffer()->GetArray();
            for(int it = 1; it <= n_ns; it++) dst_r[it + n_ns_buffer] += c_xt * src[it - 1];
            ++n_nbr;
          }
          if(n_nbr > 0){
            const double self_loss = static_cast<double>(n_nbr) * c_xt;
            for(int it = 1; it <= n_ns; it++) dst_self[it + n_ns_buffer] -= self_loss * src[it - 1];
          }
        }
      }
    }
    return;
  }

  vector<Secondary*> Resistive::Diffusion(vector<Secondary*> pre_resistive){
    vector<Secondary*> post_resistive;
    if(pre_resistive.empty()) return post_resistive;
    for(size_t isec=0;isec<pre_resistive.size();isec++){
      for(int iele=0;iele<pre_resistive.at(isec)->Get_GainedElectrons();iele++){
        int ID = pre_resistive.at(isec)->Get_PrimaryID();
        Position pos_initi = pre_resistive.at(isec)->Get_PositionFinal();
        Position pos_final = Get_FinalPosition(&pos_initi);
        Secondary *second = new Secondary(ID,pos_initi,pos_final);
        post_resistive.push_back(second);
      }
    }
    return post_resistive;
  };

  Position* Resistive::Get_FinalPosition(Position *pos_init){
    if(NO_Resistive) return pos_init;
    double xi = pos_init->Get_X();
    double yi = pos_init->Get_Y();
    double zi = pos_init->Get_Z();
    double ti = pos_init->Get_T();
    double xf = xi + Get_Diff_X(xi);
    double yf = yi + Get_Diff_Y(yi);
    double zf = zi + Get_Diff_Z(zi);
    double tf = ti + Get_Diff_T(ti);
    Position* pos= new Position(xf,yf,zf,tf);
    return pos;
  };

  double Resistive::Get_Diff_X(double x){
    double dx=0;
    cout<<"SET THIS TO ZERO"<<endl;
    dx = r->Gaus(0,sigma_res_diff);
    return dx;
  };
  double Resistive::Get_Diff_Y(double y){
    double dy=0;
    cout<<"SET THIS TO ZERO"<<endl;
    dy = r->Gaus(0,sigma_res_diff);
    return dy;
  };
  double Resistive::Get_Diff_Z(double z){
    double dz=0;
    return dz;
  };
  double Resistive::Get_Diff_T(double t){
    double dt=0;
    return dt;
  };
}
