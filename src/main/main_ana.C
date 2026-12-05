#include "TFile.h"
#include "TTree.h"
#include "TString.h"
#include "TSystem.h"
#include "TMath.h"
#include "TH1D.h"
#include "TH1I.h"
#include "TF1.h"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <fstream>
using namespace std;

const int NSIGMA_SIGNAL = 5;

// Robust Gaussian fit with peak-centered bounded recovery when the default
// unconstrained fit drifts off-peak or collapses to a sub-bin spike.
static void FitBoundedGaussian(TH1* h, TF1* f, double min_sigma, double max_sigma){
  if(!h || !f) return;
  if(h->GetEntries() <= 0){
    f->SetParameters(0.0, 0.0, max_sigma);
    return;
  }
  const int max_bin   = h->GetMaximumBin();
  const double peak_x = h->GetBinCenter(max_bin);
  const double peak_y = h->GetBinContent(max_bin);
  const double bin_w  = h->GetBinWidth(max_bin);
  const double mean_lo = peak_x - 3.0 * bin_w;
  const double mean_hi = peak_x + 3.0 * bin_w;

  // Stage 1: preserve exact default fit behavior when it converges cleanly on the peak
  f->ReleaseParameter(0);
  f->ReleaseParameter(1);
  f->ReleaseParameter(2);
  h->Fit(f, "WMQN0");
  const double raw_mean  = f->GetParameter(1);
  const double raw_sigma = f->GetParameter(2);
  if(raw_sigma >= min_sigma && raw_sigma <= max_sigma &&
     raw_mean >= mean_lo && raw_mean <= mean_hi){
    return;
  }

  // Stage 2: recover from off-peak drift or sub-bin collapse using peak-seeded bounds
  int left_bin = max_bin;
  while(left_bin > 1 && h->GetBinContent(left_bin) > 0.5 * peak_y) left_bin--;
  int right_bin = max_bin;
  while(right_bin < h->GetNbinsX() && h->GetBinContent(right_bin) > 0.5 * peak_y) right_bin++;
  const double fwhm_sigma = ((right_bin - left_bin) * bin_w) / 2.35482;
  double init_sigma = (fwhm_sigma >= min_sigma) ? fwhm_sigma : h->GetRMS();
  init_sigma = std::clamp(init_sigma, min_sigma, max_sigma);

  f->SetParameters(peak_y, peak_x, init_sigma);
  f->SetParLimits(0, 0.0, peak_y * 5.0 + 1.0);
  f->SetParLimits(1, mean_lo, mean_hi);
  f->SetParLimits(2, min_sigma, max_sigma);

  // Omit "M" (Improve) here so status == 0 directly indicates Migrad convergence
  int status = h->Fit(f, "WQBN0");
  const double fit_mean  = f->GetParameter(1);
  const double fit_sigma = std::fabs(f->GetParameter(2));
  if(status != 0 || fit_sigma < min_sigma || fit_sigma > max_sigma ||
     fit_mean < mean_lo || fit_mean > mean_hi){
    f->SetParameters(peak_y, peak_x, init_sigma);
  }
}

// Measure uTPC T0 (rising edge) and Tmax (falling edge) directly from the hit_time
// distribution via a double Fermi-Dirac (boxcar) fit, mirroring experimental calibration.
static void MeasureHitTimeT0(TTree* intree){
  if(!intree || intree->GetEntries() <= 0) return;
  TH1D h_ht("h_hit_time_t0", "h_hit_time_t0", 250, 0.0, 500.0);
  intree->Draw("hit_time>>h_hit_time_t0", "hit_type==1 && hit_time>0 && hit_time<500", "goff");
  // Detach stack histogram from gDirectory after Draw so TFile::Close never deletes it
  h_ht.SetDirectory(nullptr);
  if(h_ht.GetEntries() < 50) return;

  double probs[3] = {0.10, 0.50, 0.90};
  double q[3] = {0.0, 0.0, 0.0};
  h_ht.GetQuantiles(3, q, probs);
  const double span = std::max(20.0, q[2] - q[0]);
  const double lo = std::max(0.0, q[0] - span);
  const double hi = std::min(500.0, q[2] + span);
  const double hmax = h_ht.GetMaximum();

  TF1 fbox("f_hit_time_box", "[0]/((1+exp(-(x-[1])/[2]))*(1+exp((x-[3])/[4])))+[5]", lo, hi);
  fbox.SetParameters(hmax, q[0], 5.0, q[2], 5.0, 0.5);
  fbox.SetParLimits(0, 0.1 * hmax, 3.0 * hmax + 1.0);
  fbox.SetParLimits(1, lo, q[1]);
  fbox.SetParLimits(2, 0.5, 25.0);
  fbox.SetParLimits(3, q[1], hi);
  fbox.SetParLimits(4, 0.5, 25.0);
  fbox.SetParLimits(5, 0.0, 0.25 * hmax + 1.0);

  int status = h_ht.Fit(&fbox, "QBN0");
  if(status == 0){
    const double t0   = fbox.GetParameter(1);
    const double tmax = fbox.GetParameter(3);
    const double dt   = tmax - t0;
    // Estimate drift gap from true track z-extent via histogram (GetMaximum does not index array branches)
    TH1D h_gap_est("h_gap_est", "h_gap_est", 200, 0.0, 50.0);
    intree->Draw("ionio_posF[2]-ionio_posI[2]>>h_gap_est", "", "goff");
    h_gap_est.SetDirectory(nullptr);
    const double gap_est = (h_gap_est.GetEntries() > 0 && h_gap_est.GetMean() > 0.2) ? h_gap_est.GetMean() : 6.0;
    cout << Form("Hit-time boxcar fit: T0=%.2f ns (sig=%.2f), Tmax=%.2f ns (sig=%.2f), Tmid=%.2f ns, dT=%.2f ns, v_eff=%.4f mm/ns (gap=%.1f mm)",
                 t0, fbox.GetParameter(2), tmax, fbox.GetParameter(4),
                 0.5 * (t0 + tmax), dt, (dt > 1.0 ? gap_est / dt : 0.0), gap_est) << endl;
  }
}

static string GetDataDir(){
  const char *env = getenv("PARSIFAL_data");
  return (env && env[0] != '\0') ? string(env) : string("data");
}

bool Check_File(TString name, TTree *tree, TFile *file);

void Run_i(string ifolder, int iangle, bool append = false){

  int folder = atoi(ifolder.c_str());
  string data_dir = GetDataDir();
  ofstream outfile;
  outfile.open(Form("%s/%i/summary.txt",data_dir.c_str(),folder), append ? ios::app : ios::trunc);
  TString name_ang = Form("%s/%i/run_angle%i.root",data_dir.c_str(),folder,(int)iangle);
  TFile *infile = new TFile(name_ang);
    TTree *intree = (TTree*)infile->Get("tree");
    if(Check_File(name_ang,intree,infile)){
      if(intree->GetEntries()){
	// Raw residual CC for cut (use goff / N0 to avoid creating a TCanvas)
	TH1D *h_CC = new TH1D("h_CC","h_CC",100,-2,5);
        intree->Draw("cluster1d_positionCC_X-(ionio_posI[0]+ionio_posF[0])/2>>h_CC","cluster1d_size>0 && cluster1d_type==1 && abs(cluster1d_positionCC_X-0.5*(ionio_posF[0]+ionio_posI[0]))<5 && cluster1d_high_Q","goff");
        TF1 *f_gaus_CC = new TF1 ("f_gaus_CC","gaus");
        // Min sigma = 0.5 * bin_width (0.035 mm = 35 um) prevents sub-bin spike collapse
        const double cc_min_sigma = 0.5 * h_CC->GetBinWidth(1);
        FitBoundedGaussian(h_CC, f_gaus_CC, cc_min_sigma, 2.0);
	// Selection cut
	TString cut = Form("cluster1d_size>0 && cluster1d_type==1 && abs(cluster1d_positionCC_X-0.5*(ionio_posF[0]+ionio_posI[0])-%f)<%f && cluster1d_high_Q",f_gaus_CC->GetParameter(1),f_gaus_CC->GetParameter(2)*NSIGMA_SIGNAL);
        cout<<cut<<endl;
	// Induced charge (MPV) with bounded Landau fit and peak fallback
	TF1* f_landau = new TF1("f_landau", "landau");
        double max_e = intree->GetMaximum("tot_electron_gained");
        if(max_e <= 0) max_e = 1.0;
        TH1I* tot_e = new TH1I("tot_e", "tot_e", 400, 0, max_e);
        intree->Draw("tot_electron_gained>>tot_e", cut, "goff");
        double qind_mpv = 0.0;
        if(tot_e->GetEntries() > 0){
          double peak_x = tot_e->GetBinCenter(tot_e->GetMaximumBin());
          double rms_x  = tot_e->GetRMS();
          f_landau->SetParameters(tot_e->GetMaximum(), peak_x, rms_x > 0 ? 0.25 * rms_x : 0.05 * max_e);
          f_landau->SetParLimits(1, 0.0, max_e);
          f_landau->SetParLimits(2, 0.0, max_e);
          int fit_status = tot_e->Fit("f_landau", "WMQBN0");
          double mpv_e = f_landau->GetParameter(1);
          // Fall back to histogram peak bin if Landau fit failed or hit boundary
          if(fit_status == 0 && mpv_e > 0.0 && mpv_e < max_e) qind_mpv = mpv_e * 1.6e-4;
          else qind_mpv = peak_x * 1.6e-4;
        }
	// Cluster charge
	TH1D *h_charge = new TH1D("h_charge","h_charge",100,0,1000);
        intree->Draw("cluster1d_charge>>h_charge",cut,"goff");
	// Cluster charge / induced charge
	TH1D* rel_charge = new TH1D("rel_charge", "rel_charge", 100, 0, 1);
        intree->Draw("cluster1d_charge/(tot_electron_gained*1.6e-4)>>rel_charge", cut, "goff");
	// Size
	TH1I *h_size = new TH1I("h_size","h_size",20,0,20);
        intree->Draw("cluster1d_size>>h_size",cut,"goff");
	// Time0: fastest hit time of the signal cluster (0..500 ns covers uRWELL ~200 ns)
	TH1D *h_time0 = new TH1D("h_time0","h_time0",250,0,500);
        intree->Draw("cluster1d_time0>>h_time0",cut + " && cluster1d_time0>0 && cluster1d_time0<500","goff");
        TF1 *f_gaus_time0 = new TF1("f_gaus_time0","gaus");
        if(h_time0->GetEntries() >= 20){
          // Core Gaussian fit in peak-centered window to prevent early noise outliers from pulling sigma
          const double pk_t0 = h_time0->GetBinCenter(h_time0->GetMaximumBin());
          const double lo_t0 = std::max(0.0, pk_t0 - 40.0);
          const double hi_t0 = std::min(500.0, pk_t0 + 40.0);
          f_gaus_time0->SetRange(lo_t0, hi_t0);
          f_gaus_time0->SetParameters(h_time0->GetMaximum(), pk_t0, 10.0);
          f_gaus_time0->SetParLimits(0, 0.0, h_time0->GetMaximum() * 5.0 + 1.0);
          f_gaus_time0->SetParLimits(1, std::max(lo_t0, pk_t0 - 15.0), std::min(hi_t0, pk_t0 + 15.0));
          f_gaus_time0->SetParLimits(2, 0.5 * h_time0->GetBinWidth(1), 40.0);
          int t0_status = h_time0->Fit(f_gaus_time0, "QBRN0");
          if(t0_status != 0){
            f_gaus_time0->SetRange(0.0, 500.0);
            FitBoundedGaussian(h_time0, f_gaus_time0, 0.5 * h_time0->GetBinWidth(1), 100.0);
          }
        } else {
          FitBoundedGaussian(h_time0, f_gaus_time0, 0.5 * h_time0->GetBinWidth(1), 100.0);
        }
        // Hit-time boxcar fit for T0 / Tmax diagnostic calibration
        MeasureHitTimeT0(intree);
	// Residual TPC (require >=3 hits and exclude failed uTPC sentinel -9999)
	TString tpc_cut = cut + " && cluster1d_size>=3 && cluster1d_positionTPC_X>-9000";
	TH1D *h_TPC = new TH1D("h_TPC","h_TPC",100,-2,4);
        intree->Draw("cluster1d_positionTPC_X-(ionio_posI[0]+ionio_posF[0])/2>>h_TPC",tpc_cut,"goff");
        TF1 *f_gaus_TPC = new TF1 ("f_gaus_TPC","gaus");
        FitBoundedGaussian(h_TPC, f_gaus_TPC, 0.5 * h_TPC->GetBinWidth(1), 2.0);
	// Residual CC
	intree->Draw("cluster1d_positionCC_X-(ionio_posI[0]+ionio_posF[0])/2>>h_CC",cut,"goff");
        FitBoundedGaussian(h_CC, f_gaus_CC, cc_min_sigma, 2.0);
	// Write summary metrics (apply 500 um CC noise guard only at normal incidence)
	const Long64_t n_total = intree->GetEntries();
	const Long64_t n_sig   = intree->GetEntries(cut);
	const Long64_t n_tpc   = intree->GetEntries(tpc_cut);
	float eff = (n_total > 0) ? (float)n_sig / (float)n_total : 0.0f;
	if(iangle == 0 && f_gaus_CC->GetParameter(2)*1000>500) eff = 0;
	const float tpc_frac = (n_sig > 0) ? (float)n_tpc / (float)n_sig : 0.0f;
	const float eff_tpc  = eff * tpc_frac;
	outfile<<Form("%i \t %.4f \t %.4f \t %.4f \t %.4f \t %.0f \t \t %.0f \t \t %.1f \t \t %.2f \t %.3f",iangle,qind_mpv,h_charge->GetMean(),rel_charge->GetMean(),h_size->GetMean(),f_gaus_CC->GetParameter(2)*1000,f_gaus_TPC->GetParameter(2)*1000,f_gaus_time0->GetParameter(2),eff,eff_tpc)<<endl;
	}
      else
        cout<<name_ang<<" has no entries"<<endl;
    }
    delete infile;
}


int main(int argc, const char* argv[]){
  if(argc<2) {
    cerr<<"RUN the analysis with the configuration ID"<<endl;
    return 1;
  }
  if(argc<3){
    string folder = argv[1];
    const int n_angle = 7;
    int angles[n_angle]={0,5,7,10,15,20,30};
    // Truncate summary file once before running all angles sequentially to avoid write races
    string data_dir = GetDataDir();
    ofstream(Form("%s/%i/summary.txt", data_dir.c_str(), atoi(folder.c_str())), ios::trunc).close();
    for(int iangle=0;iangle<n_angle;iangle++){
      cout<<"RUN "<<folder<<" angle: "<<angles[iangle]<<endl;
      Run_i(folder, angles[iangle], true);
    }
  }
  else {
    string folder = argv[1];
    int angle = atoi(argv[2]);
    Run_i(folder, angle, false);
  }
  return 0;
};


  
/*
int main(int argc, const char* argv[]){
  if(argc<2) {
      cout<<"RUN the analysis with the configuration ID"<<endl;
      return 0;
  }
  int folder =atoi(argv[1]);
  ofstream outfile;
  outfile.open(Form("data/%i/summary.txt",folder));
  const int n_angle = 8;
  int angles[n_angle]={0,5,7,10,15,20,30,40};
  for(int iangle=0;iangle<7;iangle++){
    int angle = angles[iangle];
    double aangle = angle*TMath::DegToRad();
    TString name_ang = Form("data/%i/run_angle%i.root",folder,(int)angle);
    TFile *infile = new TFile(name_ang);
    TTree *intree = (TTree*)infile->Get("tree");
    if(Check_File(name_ang,intree,infile)){
      if(intree->GetEntries()){
	//Raw residual CC for cut
	TH1D *h_CC = new TH1D("h_CC","h_CC",100,-2,5);
	intree->Draw("cluster1d_positionCC_X-(ionio_posI[0]+ionio_posF[0])/2>>h_CC","cluster1d_size>0 && cluster1d_type==1 && abs(cluster1d_positionCC_X-0.5*(ionio_posF[0]+ionio_posI[0]))<5 && cluster1d_high_Q");
	TF1 *f_gaus_CC = new TF1 ("f_gaus_CC","gaus");
	h_CC->Fit("f_gaus_CC","WMQ");
	//the cut
	TString cut = Form("cluster1d_size>0 && cluster1d_type==1 && abs(cluster1d_positionCC_X-0.5*(ionio_posF[0]+ionio_posI[0])-%f)<%f && cluster1d_high_Q",f_gaus_CC->GetParameter(1),f_gaus_CC->GetParameter(2)*NSIGMA_SIGNAL);
	cout<<cut<<endl;
	//inducedCharge (MPV)
	TF1* f_landau = new TF1("f_landau", "landau");
	double max_e = intree->GetMaximum("tot_electron_gained");
	TH1I* tot_e = new TH1I("tot_e", "tot_e", 400, 0, max_e);
	intree->Draw("tot_electron_gained>>tot_e", cut);
	tot_e->Fit("f_landau", "WMQ");
	//clusterCharge
	TH1D *h_charge = new TH1D("h_charge","h_charge",100,0,1000);
	intree->Draw("cluster1d_charge>>h_charge",cut);
	//clusterCharge/inducedCharge
	TH1D* rel_charge = new TH1D("rel_charge", "rel_charge", 100, 0, 1);
	intree->Draw("cluster1d_charge/(tot_electron_gained*1.6e-4)>>rel_charge", cut);
	//Size
	TH1I *h_size = new TH1I("h_size","h_size",20,0,20);
	intree->Draw("cluster1d_size>>h_size",cut);
	//Time0
	TH1F *h_time0 = new TH1F("h_time0","h_time0",100,0,100);
	intree->Draw("cluster1d_time0>>h_time0",cut);
	TF1 *f_gaus_time0 = new TF1("f_gaus_time0","gaus");
	h_time0->Fit("f_gaus_time0","WMQ");
	//Residual TPC
	TH1D *h_TPC = new TH1D("h_TPC","h_TPC",100,-2,4);
	intree->Draw("cluster1d_positionTPC_X-(ionio_posI[0]+ionio_posF[0])/2>>h_TPC",cut);
	TF1 *f_gaus_TPC = new TF1 ("f_gaus_TPC","gaus");
	h_TPC->Fit("f_gaus_TPC","WMQ");
	//Residual CC
	intree->Draw("cluster1d_positionCC_X-(ionio_posI[0]+ionio_posF[0])/2>>h_CC",cut);
	h_CC->Fit("f_gaus_CC","WMQ");

	//echo -e "Angle \t Qind MPV \t Qread \t RatioQ \t Size \t CCres \t TPCres \t T0res"
	outfile<<Form("%i \t %.4f \t %.4f \t %.4f \t %.4f \t %.0f \t \t %.0f \t \t %.1f \t \t %.2f",angle,f_landau->GetParameter(1) * 1.6e-4,h_charge->GetMean(),rel_charge->GetMean(),h_size->GetMean(),f_gaus_CC->GetParameter(2)*1000,f_gaus_TPC->GetParameter(2)*1000,f_gaus_time0->GetParameter(2),(float)(intree->GetEntries(cut))/intree->GetEntries())<<endl;
	//outfile<<angle<<" \t "<< f_landau->GetParameter(1) * 1.6e-4 << " \t " << h_charge->GetMean() << " \t " << rel_charge->GetMean() << " \t " << h_size->GetMean() <<" \t "<< f_gaus_CC->GetParameter(2) * 1000 <<" \t  "<< f_gaus_TPC->GetParameter(2) * 1000 << " \t " << f_gaus_time0->GetParameter(2) << endl;
      }
      else
	cout<<name_ang<<" has no entries"<<endl;
    }
  }
  return 1;
};
*/
bool Check_File(TString name, TTree *tree, TFile *file){
  bool b1(0),b2(0),b3(0);
  b1=file->IsOpen();
  b2=(bool)tree;
  if(b2) b3=tree->IsFolder();
  if(b1 && b2 && b3) {
    cout<<"Init file "<<name<<endl;
    return true;
  }
  else {
    cout<<"ERROR in file "<<name<<" "<<b1<<b2<<b3<<endl;
    return false;
  }
}
