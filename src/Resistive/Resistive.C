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

    sigma_res_diff=0.35;//si usa solo nel resistivo "smearing" e non quello reale
    
    //questi si usano davvero
    sigma0 = 0.001;//0.010;//10 µm;
    tau = 6; //18; //80ns era  5ns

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
    const double d1   = std::max(1e-4, Riegler_d1_mm);
    const double d2   = std::max(0.1, geometry ? geometry->Get_DriftGap() : 6.0);
    const double hq   = std::clamp(Riegler_hq_mm, 0.0, 0.99 * d2);
    const double eps1 = Riegler_eps_r1 * eps0;
    const double eps2 = 1.0 * eps0;
    const double c1   = eps1 / d1; // insulator capacitance per unit area [ns / (Ohm * mm^2)]
    const double R_sq = (Riegler_Rsq_MOhm > 0.0)
                        ? (Riegler_Rsq_MOhm * 1e6)
                        : (tau / std::max(1e-12, sigma0 * sigma0 * c1));

    // Three-segment non-uniform k grid covering slow diffusive modes (k -> 0) and prompt peak (large k)
    std::vector<double> k_grid;
    k_grid.reserve(1600);
    auto append_lin = [&](double a, double b, int n, bool skip_first) {
      for(int i = skip_first ? 1 : 0; i < n; i++) {
        k_grid.push_back(a + (b - a) * static_cast<double>(i) / static_cast<double>(n - 1));
      }
    };
    append_lin(1e-4,   2.0,  500, false);
    append_lin(2.0,   20.0,  600, true);
    append_lin(20.0, 250.0,  500, true);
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
      const double omega = k / (R_sq * denom);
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
    return tbl;
  }

  void Resistive::Resist(){
    const int n_strip_resistive = 7;
    const int n_ch = readout->Get_N_Channels();
    if(skip_resistive) {
      #pragma omp parallel for
      for(int ich = 0; ich < n_ch; ich++){
        for(int it = 1; it <= n_ns; it++) {
          double raw_charge = readout->Get_Channel(ich)->Get_Histo_raw()->GetBinContent(it);
          readout->Get_Channel(ich)->Get_Histo_cur_buffer()->AddBinContent(it + n_ns_buffer, raw_charge);
        }
      }
    }
    else{
      // Precompute resistive charge-sharing kernel K(signed_step, sub_bin, dt) once per run (cached across events)
      const int max_dt = n_ns;
      const int n_sub = Get_Effective_SubStrip_Bins();
      const int n_steps = 2 * n_strip_resistive + 1;
      double pitch_x = 0.0, pitch_y = 0.0;
      for(int ich = 0; ich < n_ch; ich++){
        int t = readout->Get_Channel(ich)->Get_Type();
        if(t == Xview && pitch_x == 0.0) pitch_x = readout->Get_Channel(ich)->Get_Pitch();
        if(t == Yview && pitch_y == 0.0) pitch_y = readout->Get_Channel(ich)->Get_Pitch();
      }
      if(!kernel_cache_valid || pitch_x != cached_pitch_x || pitch_y != cached_pitch_y || n_sub != cached_n_sub){
        auto build_kernel = [&](double pitch) {
          if(Resistive_Model == 3) return BuildRieglerKernelTable(pitch, n_strip_resistive, max_dt, n_sub);
          std::vector<double> tbl(static_cast<size_t>(n_steps) * n_sub * max_dt, 0.0);
          if(pitch <= 0.0) return tbl;
          for(int s_idx = 0; s_idx < n_steps; s_idx++){
            const int signed_step = s_idx - n_strip_resistive;
            for(int m = 0; m < n_sub; m++){
              const double dx_m = (n_sub > 1)
                                  ? (((static_cast<double>(m) + 0.5) / static_cast<double>(n_sub) - 0.5) * pitch)
                                  : 0.0;
              double* row = &tbl[static_cast<size_t>(s_idx * n_sub + m) * max_dt];
              for(int dt = 0; dt < max_dt; dt++){
                row[dt] = Q_t(pitch, signed_step, 0.0, static_cast<double>(dt), 1.0, dx_m);
              }
            }
          }
          return tbl;
        };
        cached_kernel_x = build_kernel(pitch_x);
        cached_kernel_y = build_kernel(pitch_y);
        cached_pitch_x = pitch_x;
        cached_pitch_y = pitch_y;
        cached_n_sub = n_sub;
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
          } else {
            const double* __restrict__ raw_arr = h_raw_i->GetArray();
            for(int it = 1; it <= n_ns; it++) {
              const double raw_charge = raw_arr[it];
              if(raw_charge == 0.0) continue;
              for(int jt = it; jt <= n_ns; jt++) {
                res_arr[jt] += Q_t(pitch, signed_step, it, jt, raw_charge);
              }
            }
          }
        }
      }
      // Fill resistive current waveform
      #pragma omp parallel for
      for(int ich = 0; ich < n_ch; ich++){
        Waveform* h_res = readout->Get_Channel(ich)->Get_Histo_res();
        if(h_res->GetMaximum() == 0) continue;
        const double* __restrict__ res_arr = h_res->GetArray();
        double* __restrict__ cur_buf_arr = readout->Get_Channel(ich)->Get_Histo_cur_buffer()->GetArray();
        for(int it = 1; it <= n_ns; it++) {
          cur_buf_arr[it + n_ns_buffer] += res_arr[it] - res_arr[it - 1];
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
