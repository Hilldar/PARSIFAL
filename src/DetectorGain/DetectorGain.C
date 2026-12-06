#include "DetectorGain/DetectorGain.h"
namespace PARSIFAL2{
  DetectorGain::DetectorGain(int setup,bool MagField):
    PrintInfo(true),
    PrintNTuple(true),
    Setup(setup),
    MagneticField(MagField)
  {
    tuning_factor_gain[0] = {1};
    r = new TRandom3(SEED ? SEED + 202 : 0);
    rng_gain.Seed(SEED ? static_cast<uint64_t>(SEED) + 202ULL : static_cast<uint64_t>(r->Integer(UINT32_MAX)));
    mean_detector_gain = 8000;
    //triple-GEM
    if(Get_Setup()==0){
      collection_efficiency_stage1=0.9574;
      extraction_efficiency_stage1=0.40487;
      collection_efficiency_stage2=0.729592;
      extraction_efficiency_stage2=0.400875;
      collection_efficiency_stage3=0.718182;
      extraction_efficiency_stage3=0.515696;
      if(Get_MagneticField()) file_name="src/DetectorGain/guadagni_10M_magfield.root";
      else file_name="src/DetectorGain/guadagni_10M.root";			
      file_gain_eff = new TFile(file_name, "READ");
      h_gain_eff = (TH1F*) file_gain_eff->Get("h_gain_eff_0_825");
      use_function_gain=false;
    }
    //µRWELL: exact Polya(mean, theta=0.85) via Gamma(alpha=1+theta, beta=mean/alpha)
    else if(Get_Setup()==1){
      max_gain = static_cast<int>(10.0 * mean_detector_gain);
      collection_efficiency_stage1 = 0.888;
      polya_theta = 0.85;
      const double alpha = 1.0 + polya_theta;
      gamma_dist = std::gamma_distribution<double>(alpha, mean_detector_gain / alpha);
      use_function_gain = true;
    }
    //µRTube: exact Polya(5000, theta=0.5) via Gamma(alpha=1.5, beta=5000/1.5)
    else if(Get_Setup()==2){
      max_gain = 150000;
      collection_efficiency_stage1 = 0.888;
      polya_theta = 0.5;
      const double alpha = 1.0 + polya_theta;
      gamma_dist = std::gamma_distribution<double>(alpha, 5000.0 / alpha);
      use_function_gain = true;
    }
    else{
      cout<<"<>-<>  <>-<>  <>-<>  <>-<>  <>-<>"<<endl;
      cout<<"<>-<>      DetectorGain     <>-<>"<<endl;
      cout<<"<>-<>  Check the setup ID   <>-<>"<<endl;
      cout<<"<>-<>  <>-<>  <>-<>  <>-<>  <>-<>"<<endl;
    }
    if(Get_PrintInfo()){
      cout<<"---- New DetectorGain ----"<<endl;
      cout<<"Gain configuration : "<<Get_Setup()<<endl;
      cout<<"Gain tuning factor : "<<Get_TuningFactor()<<endl;
      cout<<"----------------------"<<endl;
    }
  };
  vector<Secondary*> DetectorGain::Gain(vector<Secondary*> pre_gain){
    vector<Secondary*> post_gain = pre_gain;
    if(post_gain.empty()) {
      Set_Total_Electron_Gained(0);
      return post_gain;
    }
    int tot_ele_gained = 0;
    for(size_t iele=0;iele<post_gain.size();iele++){
      int tot_gain = Get_Gain();
      post_gain.at(iele)->Set_GainedElectrons(tot_gain);
      tot_ele_gained += tot_gain;
    }
    Set_Total_Electron_Gained(tot_ele_gained);
    return post_gain;
  };	

  int DetectorGain::Get_Gain(){
    if      (NO_Gain) return 1;
    else if(Fix_Gain) return FIX_GAIN*Get_TuningFactor();
    //check if the electron reaches the first multiplication stage
    if(rng_gain.Uniform() > collection_efficiency_stage1){
      return 0;
    }
    else{
      int tot_gain;
      if(use_function_gain) {
        double g = gamma_dist(rng_gain);
        if(g > static_cast<double>(max_gain)) g = static_cast<double>(max_gain);
        tot_gain = static_cast<int>(g);
      } else {
        tot_gain = static_cast<int>(h_gain_eff->GetRandom());
      }
      tot_gain = static_cast<int>(tot_gain * Get_TuningFactor());
      return tot_gain;
    }
  }
}

