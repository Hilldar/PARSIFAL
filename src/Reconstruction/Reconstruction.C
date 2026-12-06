#include "Reconstruction/Reconstruction.h"
namespace PARSIFAL2{
  Reconstruction::Reconstruction(int setup, Geometry *geo, int electronics):
    PrintInfo(true),
    PrintNTuple(true),
    geometry(geo),
    Setup(setup),
    Electronics(electronics)
  {
    if(Get_Setup()==0){
      Set_Drift_Velocity(0.037); // mm/ns
      Set_T0_TPC(T0_TPC_Override >= 0.0 ? T0_TPC_Override : 141.0); // ns
    }
    else if(Get_Setup()==1){
      // Derive uRWELL drift velocity directly from ElectronDrift slope [ns/cm] -> [mm/ns]
      Set_Drift_Velocity(10.0 / Get_Effective_Drift_Time_Slope());
      // Default T0 [ns] on PARSIFAL's internal clock: t_particle (50 ns) +
      // TemporalShiftDrift[0] (120 ns) + ASIC front-end shaping/time-extraction delay
      double t0_default = 197.0; // APV25 (Fermi-Dirac half-rise fit)
      if(Electronics == 1)      t0_default = 195.0; // TIGER (T-branch threshold crossing)
      else if(Electronics == 2) t0_default = 215.0; // TORA (shaper threshold crossing)
      Set_T0_TPC(T0_TPC_Override >= 0.0 ? T0_TPC_Override : t0_default);
    }
    else{
      cout<<"<>-<>  <>-<>  <>-<>  <>-<>  <>-<>"<<endl;
      cout<<"<>-<>    Reconstruction     <>-<>"<<endl;
      cout<<"<>-<>  Check the setup ID   <>-<>"<<endl;
      cout<<"<>-<>  <>-<>  <>-<>  <>-<>  <>-<>"<<endl;      
    }
    if(Get_PrintInfo()){
      cout<<"----   New Reconstruction    ----"<<endl;
      cout<<"uTPC drift velocity : "<<Get_Drift_Velocity()<<" mm/ns"<<endl;
      cout<<"uTPC T0             : "<<Get_T0_TPC()<<" ns"<<endl;
      cout<<"----------------------"<<endl;
    }
  };
  vector<Hit*> Reconstruction::Digitize(vector<ElectronicChannel*> chan){
    vector<Hit*> hits;
    if(chan.empty() || NO_Readout || NO_Hit)return hits;
    for(size_t i=0;i<chan.size();i++){
      if(chan.at(i)->Get_AboveThr()){
	Hit* hit = new Hit(chan.at(i));
	hits.push_back(hit);
      }
    }
    // Finalize the hits
    for(size_t i=0;i<hits.size();i++) hits.at(i)->Set_HitID(static_cast<int>(i));
    return hits;
  };
  
  vector<Cluster1D*> Reconstruction::Clusterize(vector<Hit*> hit){
    vector<Cluster1D*> cluster;
    if(hit.empty() || NO_Readout || NO_Cluster || NO_Hit) return cluster;
    Set_Hit_Collection(hit);
    for(size_t i=0;i<hit.size();i++){
      if(i==0) {
	Cluster1D *clus = new Cluster1D(hit.at(0));
	cluster.push_back(clus);
      }
      else {
	const int dch = abs(Get_Hit_channel(i) - Get_Hit_channel(i-1));
	bool time_compat = true;
	// Apply temporal cut across dead-strip gaps (dch > 1) so dead_strip=2 never merges
	// out-of-time noise hits while an isolated interior time-fit outlier cannot split a contiguous cluster.
	if(Cluster_Max_dT_ns > 0.0 && dch > 1){
	  const double t_cur  = Get_Hit_T(i);
	  const double t_prev = Get_Hit_T(i-1);
	  if(t_cur >= 0.0 && t_prev >= 0.0 && std::fabs(t_cur - t_prev) > Cluster_Max_dT_ns){
	    time_compat = false;
	  }
	}
	if(Get_Hit_type(i) == Get_Hit_type(i-1) &&
	   dch <= (1+dead_strip) &&
	   time_compat){
	  cluster.at(cluster.size()-1)->Set_HitID(static_cast<int>(i));
	}
	else{
	  Cluster1D *clus = new Cluster1D(hit.at(i));
	  cluster.push_back(clus);
	}
      }
    }
    // Finalize the clusters
    for(size_t icl=0;icl<cluster.size();icl++){
      double charge=0;
      double cc=0;
      double time0=9999;
      double timeF=-9999;
      cluster.at(icl)->Set_ClusterID(static_cast<int>(icl));
      cluster.at(icl)->Set_Size();
      for(int ihit=0;ihit<cluster.at(icl)->Get_Size();ihit++){
	int hit_ID = cluster.at(icl)->Get_HitID(ihit);
	// Charge
	double hit_charge = Get_Hit_charge(hit_ID);
	charge+=hit_charge;
	// Time0
	if(Get_Hit_T(hit_ID)<time0){
	  time0=Get_Hit_T(hit_ID);
	  cluster.at(icl)->Set_Time0(time0);
	}
	// TimeF
	if(Get_Hit_T(hit_ID)>timeF){
	  timeF=Get_Hit_T(hit_ID);
	  cluster.at(icl)->Set_TimeF(timeF);
	}
	// Charge Centroid
	if(cluster.at(icl)->Get_Type()==Xview) cc += hit_charge * Get_Hit_X(hit_ID);
	if(cluster.at(icl)->Get_Type()==Yview) cc += hit_charge * Get_Hit_Y(hit_ID);
	// Link cluster and hit
	hit.at(cluster.at(icl)->Get_HitID(ihit))->Set_ClusterID(static_cast<int>(icl));
      }
      cluster.at(icl)->Set_Charge(charge);
      cluster.at(icl)->Set_Position_CC(charge != 0.0 ? cc / charge : -9999.0);
      cluster.at(icl)->Set_Position_TPC(Get_TPC(cluster.at(icl)));
    }
    // Find cluster w/ highQ | faster T
    double high_Q = -999;
    int ID_high_Q = -1;
    double fast_T = 1e9;
    int ID_fast_T = -1;
    for(size_t icl = 0; icl < cluster.size(); icl++){
      // High Q
      if(cluster.at(icl)->Get_Charge() > high_Q){
	high_Q = cluster.at(icl)->Get_Charge();
	ID_high_Q = static_cast<int>(icl);
      }
      // Fast T: select minimum valid start time
      if(cluster.at(icl)->Get_Time0() >= 0 && cluster.at(icl)->Get_Time0() < fast_T){
        fast_T = cluster.at(icl)->Get_Time0();
        ID_fast_T = static_cast<int>(icl);
      }

    }
    
    // Set high Q flag | faster T flag
    for(size_t icl=0;icl<cluster.size();icl++){
      // High Q
      if(static_cast<int>(icl)==ID_high_Q) cluster.at(icl)->Set_High_Q(true);
      else cluster.at(icl)->Set_High_Q(false);
      // Fast T
      if(static_cast<int>(icl)==ID_fast_T) cluster.at(icl)->Set_Faster(true);
      else cluster.at(icl)->Set_Faster(false);
    }
    return cluster;
  };

  double Reconstruction::Get_TPC(Cluster1D* cl1D){
    bool print_TPC = false;
    const int clustersize = cl1D->Get_Size();
    if(clustersize<TPC_min_hit) return -9999;
    vector<double> position_tpc, drift_tpc, dpos_tpc, ddrift_tpc, q_tpc;
    double gap = geometry->Get_DriftGap();
    for(int iHit=0;iHit<clustersize;iHit++){
      int hit_ID = cl1D->Get_HitID(iHit);
      double drift_velocity = Get_Drift_Velocity();
      double drift_path = (Get_Hit_T(hit_ID)-Get_T0_TPC()/*-Track_T0()*/) * drift_velocity;
      // Fill the vector with the hit info
      if(drift_path > -extra_gap_range && drift_path < extra_gap_range + gap){
	position_tpc.push_back(Get_Hit_position1D(hit_ID));
	drift_tpc.push_back(drift_path);
	if(print_TPC) cout<<"iHit: "<<iHit<<" \t hit_ID: "<<hit_ID<<" \t X: "<<Get_Hit_position1D(hit_ID)<<" \t Z: "<<drift_path<<" \t T: "<<Get_Hit_T(hit_ID)<<endl;
	dpos_tpc.push_back(sqrt(pow(Get_Pitch(hit_ID)/sqrt(12.),2) + pow(Get_Pitch(hit_ID)/sqrt(12.) * cl1D->Get_Charge()/cl1D->Get_Size() / Get_Hit_charge(hit_ID) ,2)));
	ddrift_tpc.push_back(Get_Hit_dT(hit_ID) * drift_velocity);
	q_tpc.push_back(Get_Hit_charge(hit_ID));
      }
    }
    // Corrections
    Correction_Iso(cl1D->Get_Size(),&position_tpc,&drift_tpc,&q_tpc);
    // uTPC linear fit: weighted Total Least Squares (Deming + York 2004) for x(z) = a + b * z.
    // Accounts for both strip coordinate uncertainty sigma_x and drift-time uncertainty sigma_z = sigma_t * v_d,
    // eliminating OLS regression dilution on inclined tracks while staying non-singular at 0 deg.
    if(static_cast<int>(position_tpc.size()) >= TPC_min_hit){
      if(print_TPC) for(size_t i=0;i<position_tpc.size();i++) cout<<"hit: "<<i<<" X: "<<position_tpc.at(i)<<" Z: "<<drift_tpc.at(i)<<endl;
      const size_t n_pts = position_tpc.size();
      std::vector<double> sx2(n_pts, 0.0), sz2(n_pts, 0.0);
      double sum_w = 0.0, sum_wx = 0.0, sum_wz = 0.0;
      double sum_sx2 = 0.0, sum_sz2 = 0.0;
      for(size_t i = 0; i < n_pts; ++i){
        const double sig_x = (dpos_tpc.at(i) > 1e-6) ? dpos_tpc.at(i) : 0.1;
        double sig_z = ddrift_tpc.at(i);
        if(sig_z <= 0.0) sig_z = 2.0 * Get_Drift_Velocity();
        sig_z = std::clamp(sig_z, 0.05, 2.0);
        sx2[i] = sig_x * sig_x;
        sz2[i] = sig_z * sig_z;
        const double w = 1.0 / sx2[i];
        sum_w   += w;
        sum_wx  += w * position_tpc.at(i);
        sum_wz  += w * drift_tpc.at(i);
        sum_sx2 += sx2[i];
        sum_sz2 += sz2[i];
      }
      if(sum_w <= 0.0) return -9999;

      // Exact closed-form weighted Deming slope initialization
      const double mx0 = sum_wx / sum_w;
      const double mz0 = sum_wz / sum_w;
      double Szz = 0.0, Sxx = 0.0, Sxz = 0.0;
      for(size_t i = 0; i < n_pts; ++i){
        const double w = 1.0 / sx2[i];
        const double du = drift_tpc.at(i) - mz0;
        const double dv = position_tpc.at(i) - mx0;
        Szz += w * du * du;
        Sxx += w * dv * dv;
        Sxz += w * du * dv;
      }
      if(Szz <= 1e-12) return -9999;

      const double delta = (sum_sz2 > 1e-12) ? (sum_sx2 / sum_sz2) : 1e6;
      const double A = Sxx - delta * Szz;
      const double disc = std::sqrt(A * A + 4.0 * delta * Sxz * Sxz);
      double b = 0.0;
      if(std::fabs(Sxz) > 1e-12){
        b = (A >= 0.0) ? ((A + disc) / (2.0 * Sxz))
                       : ((2.0 * delta * Sxz) / (-A + disc));
      } else {
        if(A > 0.0) return -9999;
        b = 0.0;
      }

      // Refine with exact per-point York (2004) weighted TLS iterations
      auto eval_york = [&](double slope, double& out_mx, double& out_mz) -> double {
        double Wsum = 0.0, Wx = 0.0, Wz = 0.0;
        for(size_t i = 0; i < n_pts; ++i){
          const double Wi = 1.0 / (sx2[i] + slope * slope * sz2[i]);
          Wsum += Wi;
          Wx   += Wi * position_tpc.at(i);
          Wz   += Wi * drift_tpc.at(i);
        }
        out_mx = Wx / Wsum;
        out_mz = Wz / Wsum;
        double chi2 = 0.0;
        for(size_t i = 0; i < n_pts; ++i){
          const double Wi = 1.0 / (sx2[i] + slope * slope * sz2[i]);
          const double r = (position_tpc.at(i) - out_mx) - slope * (drift_tpc.at(i) - out_mz);
          chi2 += Wi * r * r;
        }
        return chi2;
      };

      double mx = mx0, mz = mz0;
      double best_chi2 = eval_york(b, mx, mz);
      for(int iter = 0; iter < 12; ++iter){
        double num = 0.0, den = 0.0;
        for(size_t i = 0; i < n_pts; ++i){
          const double Wi = 1.0 / (sx2[i] + b * b * sz2[i]);
          const double ui = drift_tpc.at(i) - mz;
          const double vi = position_tpc.at(i) - mx;
          const double beta = Wi * (ui * sx2[i] + b * vi * sz2[i]);
          num += Wi * beta * vi;
          den += Wi * beta * ui;
        }
        if(std::fabs(den) <= 1e-12) break;
        const double b_next = num / den;
        if(!std::isfinite(b_next)) break;
        double mx_next = mx, mz_next = mz;
        const double chi2_next = eval_york(b_next, mx_next, mz_next);
        if(chi2_next <= best_chi2 + 1e-12){
          const double db = std::fabs(b_next - b);
          b = b_next;
          mx = mx_next;
          mz = mz_next;
          best_chi2 = chi2_next;
          if(db < 1e-7) break;
        } else {
          break;
        }
      }

      if(!std::isfinite(b) || std::fabs(b) > 5.0) return -9999;
      const double tpc = mx + b * (0.5 * gap - mz);
      // Draw diagnostic plot only when requested
      if(print_TPC) {
	TGraphErrors g(position_tpc.size(), &position_tpc[0], &drift_tpc[0], &dpos_tpc[0], &ddrift_tpc[0]);
	TCanvas c_tpc("c_tpc","c_tpc",800,600);
	g.Draw("AP");
	vector<double> x_mc, z_mc;
	double mc_left = ionio->Get_PositionInitial().Get_X();
	double mc_right= ionio->Get_PositionFinal().Get_X();
	for(size_t i=0;i<primi.size();i++){
	  if(primi.at(i)->Get_Position().Get_Z()>0.001 && primi.at(i)->Get_Position().Get_X()>mc_left && primi.at(i)->Get_Position().Get_X()<mc_right){
	    x_mc.push_back(primi.at(i)->Get_Position().Get_X());
	    z_mc.push_back(primi.at(i)->Get_Position().Get_Z());
	  }
	}
	c_tpc.Update();
	TGraph g_mc(z_mc.size(),&x_mc[0],&z_mc[0]);
	g_mc.SetMarkerStyle(24);
	g_mc.SetMarkerColor(kBlue);
	g.GetYaxis()->SetRangeUser(0,gap);
	g.SetMarkerStyle(20);
	g.SetMarkerColor(kRed);
	TLine l_recY(c_tpc.GetUxmin(),0.5*gap,tpc,0.5*gap);
	l_recY.SetLineColor(kRed);
	l_recY.Draw("");
	TLine l_recX(tpc,0,tpc,0.5*gap);
	l_recX.SetLineColor(kRed);
	l_recX.Draw("");
	double mc_half_gap = 0.5*(ionio->Get_PositionFinal().Get_X()+ionio->Get_PositionInitial().Get_X());
	TLine l_mcX(mc_half_gap,0,mc_half_gap,gap);
        l_mcX.SetLineColor(kBlue);
        l_mcX.Draw();
	TLine l_mcX_left(mc_left,0,mc_left,gap);
	l_mcX_left.SetLineColor(kBlue);
	l_mcX_left.SetLineStyle(10);
	l_mcX_left.Draw();
	TLine l_mcX_right(mc_right,0,mc_right,gap);
	l_mcX_right.SetLineColor(kBlue);
	l_mcX_right.SetLineStyle(10);
        l_mcX_right.Draw();
	g_mc.Draw("same *");
	gSystem->Exec("mkdir -p tpcplot");
	if(cl1D->Get_Type()==1) c_tpc.SaveAs(Form("tpcplot/tpc_event_%f.png",tpc));
      }
      Set_is_TPC(cl1D,true);
      return tpc;
    }
    return -9999;
  };

  void Reconstruction::Correction_Iso(int NHit, vector<double> *XYV, vector<double> *Z, vector<double> *Q){
    if(NO_uTPC_Correction) return;
    int good = XYV->size();
    if(NHit<TPC_min_hit || good<TPC_min_hit) return;
    for (int i = 0; i < good; ++i) XYV->at(i) = 10.*XYV->at(i);
    double m_corr = -0.45 ;
    double q_corr =  0.36 ;
    double m_y_correction = 0.294905 + NHit * (-0.025459);
    double q_y_correction = -0.41335 + NHit * 0.01714;

    if (NHit>=5) m_corr += (-0.002936) * pow(NHit,2) + (0.02494)  * NHit + (0.01097);
    if (NHit<5)  m_corr += (0.06);
    if (NHit>=5) q_corr += (0.002964)  * pow(NHit,2) + (-0.02983) * NHit + (0.01258);
    if (NHit<5)  q_corr += (-0.06);

    if (Z->at(0)>Z->at(good-1)){
      for (int i = 0; i < good; ++i){
          if (i!=good-1)  XYV->at(i) = XYV->at(i) - ((double)Q->at(i+1)/Q->at(i)) * (m_corr) + q_corr;
          if (i==0)       XYV->at(i) = XYV->at(i) - ((double)Q->at(i+1)/Q->at(i)) * (0.20) + (-0.25);
          if (i==good-1)  XYV->at(i) = XYV->at(i) - (0.18);
      }
      for(int i=0;i<good;i++){
        XYV->at(i) = XYV->at(i) - m_y_correction * i + q_y_correction;
        if (good>=5) XYV->at(i) = XYV->at(i) - (0.002964) * pow(NHit,2) + (-0.02783) * NHit + (0.01258);
        if (good<5)  XYV->at(i) = XYV->at(i) - (-0.06);
      }
    }
    if (Z->at(0)<Z->at(good-1)){
      for (int i = 0; i < good; ++i){
          if (i!=0)       XYV->at(i) = XYV->at(i) + ((double)Q->at(i-1)/Q->at(i)) * (m_corr) + q_corr;
          if (i==good-1)  XYV->at(i) = XYV->at(i) + ((double)Q->at(i-1)/Q->at(i)) * (0.20) + (-0.25);
          if (i==0)       XYV->at(i) = XYV->at(i) + (0.18);
      }
      for(int i=0;i<good;i++){
        XYV->at(i) = XYV->at(i) - m_y_correction * i + q_y_correction;
        if (good>=5) XYV->at(i) = XYV->at(i) - (0.002964) * pow(NHit,2) + (-0.02783) * NHit + (0.01258);
        if (good<5)  XYV->at(i) = XYV->at(i) - (-0.06);
      }
    }

    for (int i = 0; i < good; ++i) XYV->at(i)=0.1*XYV->at(i);
    return;
  };
}
