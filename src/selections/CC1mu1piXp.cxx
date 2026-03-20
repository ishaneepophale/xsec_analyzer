// XSecAnalyzer includes
#include "XSecAnalyzer/FiducialVolume.hh"
#include "XSecAnalyzer/Functions.hh"
#include "XSecAnalyzer/TreeUtils.hh"

#include "XSecAnalyzer/Selections/CC1mu1piXp.hh"
#include "XSecAnalyzer/Selections/EventCategoriesXp.hh"

#include <TMVA/Reader.h>
#include "TFile.h"
#include <iostream>
#include "TLine.h"

CC1mu1piXp::CC1mu1piXp() : SelectionBase( "CC1mu1piXp" ) {
  CalcType = kOpt1;
  fPP = new TF1( "fPP", "29.354172*x-14.674918", 0.3, 0.5 );
}

void CC1mu1piXp::define_constants() {
  this->define_true_FV( 10., 246., -101., 101., 10., 986. );
  this->define_reco_FV( 10., 246., -101., 101., 10., 986. );
  this->define_containment_FV(10.,246.,-101.,101.,10.,986.);
       
	tmvaReader = new TMVA::Reader();
        tmvaReader->AddVariable("trk_bragg_p_v", &trk_bragg_p_v_tmva);
        tmvaReader->AddVariable("trk_bragg_mu_v", &trk_bragg_mu_v_tmva);
        tmvaReader->AddVariable("trk_bragg_mip_v", &trk_bragg_mip_v_tmva);
        tmvaReader->AddVariable("trk_llr_pid_score_v", &trk_llr_pid_score_v_tmva);
        tmvaReader->AddVariable("trk_score_v", &trk_score_v_tmva);
        //      tmvaReader->AddVariable("trk_len_v", &trk_len_v_tmva);
        tmvaReader->AddVariable("trk_sce_end_x_v", &trk_sce_end_x_v_tmva);
        tmvaReader->AddVariable("trk_sce_end_y_v", &trk_sce_end_y_v_tmva);
        tmvaReader->AddVariable("trk_sce_end_z_v", &trk_sce_end_z_v_tmva);
        //tmvaReader->AddVariable("isContained_out", &isContained_tmva);
        //
        tmvaReader_mu = new TMVA::Reader();
        tmvaReader_mu->AddVariable("trk_bragg_p_v", &trk_bragg_p_v_tmva_mu);
        tmvaReader_mu->AddVariable("trk_bragg_mu_v", &trk_bragg_mu_v_tmva_mu);
        tmvaReader_mu->AddVariable("trk_bragg_mip_v", &trk_bragg_mip_v_tmva_mu);
        tmvaReader_mu->AddVariable("trk_llr_pid_score_v", &trk_llr_pid_score_v_tmva_mu);
        tmvaReader_mu->AddVariable("trk_score_v", &trk_score_v_tmva_mu);
        tmvaReader_mu->AddVariable("trk_len_v", &trk_len_v_tmva_mu);
        tmvaReader_mu->AddVariable("trk_sce_end_x_v", &trk_sce_end_x_v_tmva_mu);
        tmvaReader_mu->AddVariable("trk_sce_end_y_v", &trk_sce_end_y_v_tmva_mu);
        tmvaReader_mu->AddVariable("trk_sce_end_z_v", &trk_sce_end_z_v_tmva_mu);

        tmvaReader_pi = new TMVA::Reader();
        tmvaReader_pi->AddVariable("trk_bragg_p_v", &trk_bragg_p_v_tmva_pi);
        tmvaReader_pi->AddVariable("trk_bragg_mu_v", &trk_bragg_mu_v_tmva_pi);
        tmvaReader_pi->AddVariable("trk_bragg_mip_v", &trk_bragg_mip_v_tmva_pi);
        tmvaReader_pi->AddVariable("trk_llr_pid_score_v", &trk_llr_pid_score_v_tmva_pi);
        tmvaReader_pi->AddVariable("trk_score_v", &trk_score_v_tmva_pi);
        //      tmvaReader_pi->AddVariable("trk_len_v", &trk_len_v_tmva_pi);
        tmvaReader_pi->AddVariable("trk_sce_end_x_v", &trk_sce_end_x_v_tmva_pi);
        tmvaReader_pi->AddVariable("trk_sce_end_y_v", &trk_sce_end_y_v_tmva_pi);
        tmvaReader_pi->AddVariable("trk_sce_end_z_v", &trk_sce_end_z_v_tmva_pi);

        std::string weightFileName = "/home/lar/ipophale/booster_decision_tree/dataset_MIP_BDT_no_len/weights/TMVAClassification_BDT.weights.xml";
        tmvaReader->BookMVA("BDT",  weightFileName.c_str());

        std::string weightFileName_mu = "/home/lar/ipophale/booster_decision_tree/dataset_muon_BDT/weights/TMVAClassification_BDT.weights.xml";
        tmvaReader_mu->BookMVA("BDT",  weightFileName_mu.c_str());

        std::string weightFileName_pi = "/home/lar/ipophale/booster_decision_tree/dataset_pion_BDT_no_len/weights/TMVAClassification_BDT.weights.xml";
        tmvaReader_pi->BookMVA("BDT",  weightFileName_pi.c_str());

}

int CC1mu1piXp::categorize_event( AnalysisEvent* Event ) {

  // Real data has a bogus true neutrino PDG code that is not one of the
  // allowed values (±12, ±14, ±16)
  //



 // is this EXT only? can change name
   /* int abs_mc_nu_pdg = std::abs( Event->mc_nu_pdg_ );
    Event->is_mc_ = ( abs_mc_nu_pdg == ELECTRON_NEUTRINO ||
      abs_mc_nu_pdg == MUON_NEUTRINO || abs_mc_nu_pdg == TAU_NEUTRINO );
    if ( !Event->is_mc_ ) {
      return kEXT;
    }*/

  int abs_mc_nu_pdg = std::abs( Event->mc_nu_pdg_ );
  Event->is_mc_ = ( abs_mc_nu_pdg == ELECTRON_NEUTRINO
    || abs_mc_nu_pdg == MUON_NEUTRINO || abs_mc_nu_pdg == TAU_NEUTRINO );
  if ( !Event->is_mc_ ) {
    return kUnknown;
  }

 // We shouldn't ever get here, but return "unknown" just in case
   // std::cout << "Warning: Unknown event! Check the categorization logic." << std::endl;
   // return kUnknown;

//std::cout<<"This is fine 1" <<std::endl;

 bool MCVertexInFV = point_inside_FV( this->true_FV(),
    Event->mc_nu_vx_, Event->mc_nu_vy_, Event->mc_nu_vz_ );
  if ( !MCVertexInFV ) {
    return kOOFV;
  }
   // return kNuMuCCOther;
   //
  if ( Event->mc_nu_ccnc_ == NEUTRAL_CURRENT ) {
       // if(Event->mc_npi0_ > 0) return kNCPi0;
        return kNC;
    }

if ( std::abs(Event->mc_nu_pdg_) == ELECTRON_NEUTRINO ) {

	return kNuECC;

//        if(Event->mc_npi0_ > 0) return kNueCCPi0;
        //else return kNueCCOther;
    }

bool Is_CC1mu1piXp_event = sig_ccnc_ && sig_is_numu_ && sig_one_muon_above_thresh_;//&& sig_one_charged_pion_
//&& sig_no_pions_  && sig_no_kaons_ && TrueCandidateMuonP.Mag() > 0.1 && TrueCandidatePionP.Mag() >0.1;

if (std::abs(Event->mc_nu_pdg_) == MUON_NEUTRINO) {
        // signal events
        if ( Is_CC1mu1piXp_event) return kNumuCC_sig;
        // non-signal nues
        //else return kNumuCCOther;
   
}
//bool isNC = ( Event->mc_nu_ccnc_ == NEUTRAL_CURRENT );
  // DB Currently only one NC category is supported so test first.
  // Will likely want to change this in the future
 // if (isNC) return kNC;

  //if ( Event->mc_nu_pdg_ == ELECTRON_NEUTRINO ) {
   // return kNuECC;
  //}
 /* if ( !(Event->mc_nu_pdg_ == MUON_NEUTRINO) ) {
    return kOther;
  }*/
 //std::cout << "Warning: Unknown event! Check the categorization logic." << std::endl;
   return kUnknown;


// Boolean which basically MC Signal selection without requesting a
  // particular number of protons (N >= 1)
  /*bool Is_CC1muNp0pi_Event = (sig_mc_n_threshold_proton >= 1)
    && sig_no_pions_ && sig_one_muon_above_thresh_ && sig_no_heavy_mesons_;

  if ( Is_CC1muNp0pi_Event ) {
    if (sig_mc_n_threshold_proton == 1) {
      if ( Event->mc_nu_interaction_type_ == 0 ) return kNuMuCC1p0pi_CCQE; //QE
      else if ( Event->mc_nu_interaction_type_ == 10 ) {
        return kNuMuCC1p0pi_CCMEC; // MEC
      }
      else if ( Event->mc_nu_interaction_type_ == 1 ) {
        return kNuMuCC1p0pi_CCRES; // RES
      }
      else return kNuMuCCMp0pi_Other;
} else if (sig_mc_n_threshold_proton == 2) {
      if ( Event->mc_nu_interaction_type_ == 0 ) return kNuMuCC2p0pi_CCQE; //QE
      else if ( Event->mc_nu_interaction_type_ == 10 ) {
        return kNuMuCC2p0pi_CCMEC; // MEC
      }
      else if ( Event->mc_nu_interaction_type_ == 1 ) {
        return kNuMuCC2p0pi_CCRES; // RES
      }
      else return kNuMuCCMp0pi_Other;
 } else { // i.e. >=3
      if ( Event->mc_nu_interaction_type_ == 0 ) return kNuMuCCMp0pi_CCQE; //QE
      else if ( Event->mc_nu_interaction_type_ == 10 ) {
        return kNuMuCCMp0pi_CCMEC; // MEC
      }
      else if ( Event->mc_nu_interaction_type_ == 1 ) {
        return kNuMuCCMp0pi_CCRES; // RES
      }
      else return kNuMuCCMp0pi_Other;
    }
  }
else if (!sig_no_pions_) {
    return kNuMuCCNpi;
  } else if (sig_mc_n_threshold_proton == 0) {
    if ( Event->mc_nu_interaction_type_ == 0 ) return kNuMuCC0p0pi_CCQE; // QE
    else if ( Event->mc_nu_interaction_type_ == 10 ) {
      return kNuMuCC0p0pi_CCMEC; // MEC
    }
    else if ( Event->mc_nu_interaction_type_ == 1 ) {
      return kNuMuCC0p0pi_CCRES; // RES
    }
    else return kNuMuCC0p0pi_Other;
  }
  return kNuMuCCOther;
*/

// Boolean which basically MC Signal selection without requesting a
  // particular number of protons (N >= 1)
  //bool Is_CC1mu1piXp_Event = (sig_mc_n_threshold_proton >= 1)
    //&& sig_has_a_pion_ && sig_one_muon_above_thresh_ && sig_no_heavy_mesons_;
//what interaction type to use here? There is nO res with 1pi
//std::cout<<"This is fine 2"<< std::endl;
}//categorise event loop

void CC1mu1piXp::compute_reco_observables( AnalysisEvent* Event ) {

if(CandidateMuonIndex != -1){


candidate_muon_mom_mcs = Event->track_mcs_mom_mu_->at(CandidateMuonIndex);

}

}

void CC1mu1piXp::compute_true_observables( AnalysisEvent* Event ) {

if(truemuonindex != -1){

double CandidateMuonPx = Event->mc_nu_daughter_px_->at(truemuonindex);
double CandidateMuonPy = Event->mc_nu_daughter_py_->at(truemuonindex);
double CandidateMuonPz = Event->mc_nu_daughter_pz_->at(truemuonindex);


//double CandidateMuonPx = Event->pfp_true_px_->at(truemuonindex);

//double CandidateMuonPy = Event->pfp_true_py_->at(truemuonindex);
//double CandidateMuonPz = Event->pfp_true_pz_->at(truemuonindex);
TVector3 BackTrackCandidateMuonP(CandidateMuonPx, CandidateMuonPy, CandidateMuonPz );
candidate_muon_mom_true = BackTrackCandidateMuonP.Mag();

}

}

bool CC1mu1piXp::define_signal( AnalysisEvent* Event ) {

//TMVA stuff

std::cout << "Signal called\n";



std::cout<<"Signal is being called" <<std::endl;

  // =====================================
  // DB Calculate the values which we need
  sig_mc_n_threshold_muon = 0;
  sig_mc_n_threshold_proton = 0;
  sig_mc_n_threshold_pion0 = 0;
  sig_mc_n_threshold_pionpm = 0;
  sig_mc_n_heaviermeson = 0;
  sig_mc_n_kaons =0;
  //TVector3 TrueCandidateMuonP;
  //TVector3 TrueCandidatePionP;

//std::cout<<"This is fine 3"<<std::endl;

  for ( size_t p = 0u; p < Event->mc_nu_daughter_pdg_->size(); ++p ) {
    int pdg = Event->mc_nu_daughter_pdg_->at( p );
    TVector3 MCParticle( Event->mc_nu_daughter_px_->at(p),
      Event->mc_nu_daughter_py_->at(p), Event->mc_nu_daughter_pz_->at(p) );
    double CandidateTrueMuonPx = Event->mc_nu_daughter_px_->at(p);
    double CandidateTrueMuonPy = Event->mc_nu_daughter_py_->at(p);
    double CandidateTrueMuonPz = Event->mc_nu_daughter_pz_->at(p);
   // TVector3 TrueCandidateMuonP;//(CandidateTrueMuonPx, CandidateTrueMuonPy, CandidateTrueMuonPz );

   std::cout<<"	Signal A "<< std::endl;

    double CandidateTruePionPx = Event->mc_nu_daughter_px_->at(p);
    double CandidateTruePionPy = Event->mc_nu_daughter_py_->at(p);
    double CandidateTruePionPz = Event->mc_nu_daughter_pz_->at(p);
   // TVector3 TrueCandidatePionP;//(CandidateTruePionPx, CandidateTruePionPy, CandidateTruePionPz );

     double mc_muon_momentum = -999.9;
     double mc_pion_momentum = -999.9;
     //TVector3 mc_muon_mom;
     //TVector3 mc_pion_mom;
 std::cout<<" Signal B "<< std::endl;


    double ParticleMomentum = MCParticle.Mag();
//std::cout<<"This is fine 4" <<std::endl;

    if ( std::abs(pdg) == MUON && ParticleMomentum > 0.0 ) {

 std::cout<<" Signal C "<< std::endl;

      sig_mc_n_threshold_muon++;
      truemuonindex = p;
      //TrueCandidateMuonP.SetXYZ(CandidateTrueMuonPx, CandidateTrueMuonPy, CandidateTrueMuonPz );
      TrueCandidateMuonP.SetXYZ(Event->mc_nu_daughter_px_->at(p),Event->mc_nu_daughter_py_->at(p),Event->mc_nu_daughter_pz_->at(p));
std::cout<<"True Candidate Muon " << TrueCandidateMuonP.Mag() << std::endl;

    }
    else if ( pdg == PROTON && ParticleMomentum >= 0.0 ) {
      sig_mc_n_threshold_proton++;
      trueprotonindex = p;
    }
    else if ( pdg == PI_ZERO ) {
      sig_mc_n_threshold_pion0++;
    }
    else if ( std::abs(pdg) == PI_PLUS && ParticleMomentum > 0.0 ) { //changed from 0.07 to 0.1
      sig_mc_n_threshold_pionpm++;
      TrueCandidatePionP.SetXYZ(Event->mc_nu_daughter_px_->at(p),Event->mc_nu_daughter_py_->at(p),Event->mc_nu_daughter_pz_->at(p));


    }

    else if ( (std::abs(pdg) == 312) || (pdg == 310) || (pdg == 130) || (pdg == 311)){
	sig_mc_n_kaons++;
    }
	
    else if ( pdg != PI_ZERO && std::abs(pdg) != PI_PLUS
      && is_meson_or_antimeson(pdg) )
    {
      sig_mc_n_heaviermeson++;
    }
//    if((sig_mc_n_threshold_muon ==1) && ( sig_mc_n_threshold_pionpm == 1)){
//	true_mu_pi_opening_angle = TrueCandidateMuonP.Angle(TrueCandidatePionP);
  //  }
 std::cout<<" Signal D "<< std::endl;


  }

  //  if((sig_mc_n_threshold_muon ==1) && ( sig_mc_n_threshold_pionpm == 1)){

//        true_mu_pi_opening_angle = TrueCandidateMuonP.Angle(TrueCandidatePionP);
 //   }
	
	 
// ===========================================================
  // Calculate the booleans related to the different signal cuts

  sig_truevertex_in_fv_ = point_inside_FV( this->true_FV(), Event->mc_nu_vx_,
    Event->mc_nu_vy_, Event->mc_nu_vz_ );

  sig_recovertex_in_fv_ = point_inside_FV( this->reco_FV(), Event->nu_vx_,
    Event->nu_vy_, Event->nu_vz_ );
//std::cout<<"This is fine 5" << std::endl;
//
 std::cout<<" Signal E "<< std::endl;


  sig_ccnc_= ( Event->mc_nu_ccnc_ == CHARGED_CURRENT );
  sig_is_numu_ = (std::abs( Event->mc_nu_pdg_) == MUON_NEUTRINO );
  //std::cout<<"This is the mc_nu_pdg "<< Event->mc_nu_pdg_ <<std::endl;
  sig_one_muon_above_thresh_ = ( sig_mc_n_threshold_muon == 1 );
  sig_one_proton_above_thresh_ = ( sig_mc_n_threshold_proton > 0 ); //the name is misleading here we are saying any number of protons are allowed
  sig_no_pions_ =  (sig_mc_n_threshold_pion0 == 0);   //Misleading, has 1 pion
   // && (sig_mc_n_threshold_pionpm == 1) );
  sig_one_charged_pion_ =(sig_mc_n_threshold_pionpm == 1); 
  sig_no_heavy_mesons_ = ( sig_mc_n_heaviermeson == 0 );
  sig_no_kaons_ = (sig_mc_n_kaons ==0);

// ====================
  // Is the event signal?
  //
  std::cout<<" Signal F "<< std::endl;


  bool isSignal =  sig_truevertex_in_fv_  && sig_ccnc_ 
    && sig_is_numu_ && sig_one_muon_above_thresh_; //&& sig_one_charged_pion_
      //&& sig_no_pions_  && sig_no_kaons_ && TrueCandidateMuonP.Mag() > 0.1 && TrueCandidatePionP.Mag() >0.1; //sig_no_heavy_mesons_; //&& sig_one_proton_above_thresh_
     // && sig_mc_n_threshold_pionpm

     //
    // std::cout<<"Exiting signal here" <<std::endl;
if(isSignal){

    if(sig_truevertex_in_fv_) sig_truevertex_fv++;
    if(sig_ccnc_)             sig_ccnc++;
    if(sig_is_numu_)          sig_numu++;
    if(sig_one_muon_above_thresh_) sig_one_muon++;

}

  return isSignal; 
   //return true;
 std::cout<<" Signal G "<< std::endl;




}


//std::cout <<"This is fine 6"<< std::endl;

bool CC1mu1piXp::selection( AnalysisEvent* Event) {

std::cout << "Selection called\n";

 std::cout<<" Selection A "<< std::endl;


//std::cout<< "This is fine 6" << std::endl;

  // Requirement for exactly one neutrino slice
  if (Event->nslice_ == 1) sel_nslice_eq_1_ = true;
  sel_topo_cut_passed_ = Event->topological_score_ > 0.67; //changed here

 // ======================================================================
  // Requirement for exactly 2 tracks and 0 showers for a CC1p0pi selection

  int reco_shower_count = 0;
  int reco_track_count = 0;
  std::vector<int> CandidateIndex;

 std::cout<<" Selection B "<< std::endl;


  for ( int p = 0; p < Event->num_pf_particles_; ++p ) {
    // Only check direct neutrino daughters (generation == 2)
    unsigned int generation = Event->pfp_generation_->at( p );
    if ( generation != 2u ) continue;

    float tscore = Event->pfp_track_score_->at( p );
    if ( tscore <= TRACK_SCORE_CUT ) {
      ++reco_shower_count;
    } else {
      ++reco_track_count;
      CandidateIndex.push_back(p);
    }

  } 

 std::cout<<" Selection C "<< std::endl;


  if (reco_shower_count == 0) sel_nshower_eq_0_ = true;
  if (reco_track_count > 2) sel_ntrack_gt_2_ = true; //CHANGED HERE

 // ==============================================
  // Identify candidate muon & proton
  // Muon = the one with the highest LLR PID Score
  // Proton = the one with the lowest LLR PID Score

  //int CandidateMuonIndex = -1;
  //int CandidateProtonIndex = -1;
  //int CandidatePionIndex = -1;

// std::cout<<"CandidateMuonIndex1 is  "<< CandidateMuonIndex << std::endl;

 
 //std::cout<<"This is fine 7" << std::endl;

  TVector3 reco_primary_vtx(Event->nu_vx_,Event->nu_vy_,Event->nu_vz_);

  if (sel_ntrack_gt_2_) {

 std::cout<<" Selection D "<< std::endl;


    for (size_t i_pfp = 0; i_pfp < Event->track_length_->size(); i_pfp++) {

	TVector3 track_start_ia (Event->track_startx_->at(i_pfp),Event->track_starty_->at(i_pfp),Event->track_startz_->at(i_pfp));
	      TVector3 nu_to_track_dist_ia (track_start_ia - reco_primary_vtx);

	if((Event->pfp_generation_->at(i_pfp) ==2)&&(Event->pfp_track_score_->at(i_pfp) >= 0.5)
	      && (Event->track_llr_pid_score_->at(i_pfp) > -1) && (Event->track_llr_pid_score_->at(i_pfp) < 2)
	      && (Event->trk_bragg_p_v->at(i_pfp)  > 0) && (Event->trk_bragg_p_v->at(i_pfp)  < 500) 
	       && (Event->trk_bragg_mu_v->at(i_pfp) > 0) && (Event->trk_bragg_mu_v->at(i_pfp) < 500)
	       && (Event->trk_bragg_mip_v->at(i_pfp)> 0) && (Event->trk_bragg_mip_v->at(i_pfp)< 500) 
	       && (Event->track_length_->at(i_pfp) < 1e6) && (Event->track_length_->at(i_pfp) > 0)
	       ){

	      trk_bragg_p_v_tmva = Event->trk_bragg_p_v->at(i_pfp);
	      trk_bragg_mu_v_tmva = Event->trk_bragg_mu_v->at(i_pfp);
	      trk_bragg_mip_v_tmva = Event->trk_bragg_mip_v->at(i_pfp);
	      trk_llr_pid_score_v_tmva = Event->track_llr_pid_score_->at(i_pfp);
	      trk_score_v_tmva = Event->pfp_track_score_->at(i_pfp);
	      trk_len_v_tmva = Event->track_length_->at(i_pfp);
	      trk_sce_end_x_v_tmva = Event->track_endx_->at(i_pfp);
	      trk_sce_end_y_v_tmva = Event->track_endy_->at(i_pfp);
	      trk_sce_end_z_v_tmva = Event->track_endz_->at(i_pfp);
	      tmvaOutput_mip = tmvaReader->EvaluateMVA("BDT");

	// std::cout<<"CandidateMuonIndex2 is "<< CandidateMuonIndex << std::endl;


	if((Event->track_llr_pid_score_->at(i_pfp) > 0.2) && ( Event->track_length_->at(i_pfp) > 10) 
	    && ( Event->pfp_track_score_->at(i_pfp) > 0.8) && (nu_to_track_dist_ia.Mag() <= 4)){//&&  (tmvaOutput_mip >= -0.1) ){
	//	if ( Event->pfp_reco_pdg_->at(i_pfp) == MUON ) {
      			sel_muoncandidate_tracklike_ = true;
    			//}
		// std::cout<<"CandidateMuonIndex3 is "<< CandidateMuonIndex << std::endl;

		if(CandidateMuonIndex == -1){ 
			CandidateMuonIndex = i_pfp;

		}
		// std::cout<<"CandidateMuonIndex4 is "<< CandidateMuonIndex << std::endl;

		//else if( (Event->track_length_->at(i_pfp) > Event->track_length_->at(CandidateMuonIndex))){
		 // CandidateMuonIndex = i_pfp;
		//}
	} 
	//std::cout<<"CandidateMuonIndex5 is "<< CandidateMuonIndex <<std::endl;
 }
 }

if(sel_muoncandidate_tracklike_) {
    muon_candidate_counter++;
}

  std::cout<<" Selection E "<< std::endl;


 //std::cout<<"CandidateMuonIndex is "<< CandidateMuonIndex << std::endl;

 //std::cout<<"This is fine 8" << std::endl;
 //


if(CandidateMuonIndex != -1){

//std::cout<<"CandidateMuonIndex is "<< CandidateMuonIndex << std::endl;
//std::cout<<"This is 8.1 "<< std::endl;

muon_in_gap = ((Event->pfp_hitsU_->at(CandidateMuonIndex)>=1) && (Event->pfp_hitsV_->at(CandidateMuonIndex)>=1)&& (Event->pfp_hitsY_->at(CandidateMuonIndex)>=1));

//std::cout<<"This is muon in gap "<< muon_in_gap <<std::endl;
//muon momentum calc
//
 std::cout<<" Selection F "<< std::endl;


//candidate_muon_mom_mcs = Event->track_mcs_mom_mu_->at(CandidateMuonIndex); //GeV

//std::cout<<"This is 8.2 "<< std::endl;

//std::cout<<"This is muon index "<< CandidateMuonIndex <<std::endl;

//std::cout<<"This is the size "<< Event->track_mcs_mom_mu_->size() <<std::endl;

/*if (CandidateMuonIndex >= 0 &&
    CandidateMuonIndex < Event->track_mcs_mom_mu_->size()) {

    candidate_muon_mom_mcs =
        Event->track_mcs_mom_mu_->at(CandidateMuonIndex);
}
else {
    // handle missing MCS momentum
    candidate_muon_mom_mcs = -999;
}*/

/*double CandidateMuonPx = Event->pfp_true_px_->at(CandidateMuonIndex);

double CandidateMuonPy = Event->pfp_true_py_->at(CandidateMuonIndex);
double CandidateMuonPz = Event->pfp_true_pz_->at(CandidateMuonIndex);
TVector3 BackTrackCandidateMuonP(CandidateMuonPx, CandidateMuonPy, CandidateMuonPz );
candidate_muon_mom_true = BackTrackCandidateMuonP.Mag(); // GeV
*/
//std::cout<<"This is 8.3 "<< std::endl;
// For contained muons
//
 double MuonTrackEndX = Event->track_endx_->at(CandidateMuonIndex);
 double MuonTrackEndY = Event->track_endy_->at(CandidateMuonIndex);
 double MuonTrackEndZ = Event->track_endz_->at(CandidateMuonIndex);

//std::cout<<"This is 8.4 "<< std::endl;

 CandidateMuonTrackEndContainment = point_inside_FV( this->containment_FV(),
        MuonTrackEndX, MuonTrackEndY, MuonTrackEndZ );

 if(CandidateMuonTrackEndContainment){

//std::cout<<"This is 8.5 "<<std::endl;

candidate_muon_mom_range = Event->track_range_mom_mu_->at(CandidateMuonIndex); 

}

//std::cout<<"This is 8.6 "<< std::endl;I
//
 std::cout<<" Selection G "<< std::endl;


}


else return false; 

//std::cout<<"Muon in gap "<< muon_in_gap << std::endl;
 
 //std::cout<<"This is fine 9" << std::endl;

for (size_t i_pfp_2 = 0; i_pfp_2 < Event->track_length_->size(); i_pfp_2++) {

 //std::cout<<"This is fine 9" << std::endl;


        TVector3 track_start_ib (Event->track_startx_->at(i_pfp_2),Event->track_starty_->at(i_pfp_2),Event->track_startz_->at(i_pfp_2));
              TVector3 nu_to_track_dist_ib (track_start_ib - reco_primary_vtx);

	 double PionTrackEndX = Event->track_endx_->at(i_pfp_2);
         double PionTrackEndY = Event->track_endy_->at(i_pfp_2);
         double PionTrackEndZ = Event->track_endz_->at(i_pfp_2);

         bool CandidatePionTrackEndContainment_1 = point_inside_FV( this->containment_FV(),
         PionTrackEndX, PionTrackEndY, PionTrackEndZ );


	 if((Event->pfp_generation_->at(i_pfp_2) ==2)&&(Event->pfp_track_score_->at(i_pfp_2) >= 0.5)
              && (Event->track_llr_pid_score_->at(i_pfp_2) > -1) && (Event->track_llr_pid_score_->at(i_pfp_2) < 2)
              && (Event->trk_bragg_p_v->at(i_pfp_2)  > 0) && (Event->trk_bragg_p_v->at(i_pfp_2)  < 500)
               && (Event->trk_bragg_mu_v->at(i_pfp_2) > 0) && (Event->trk_bragg_mu_v->at(i_pfp_2) < 500)
               && (Event->trk_bragg_mip_v->at(i_pfp_2)> 0) && (Event->trk_bragg_mip_v->at(i_pfp_2)< 500)
               && (Event->track_length_->at(i_pfp_2) < 1e6) && (Event->track_length_->at(i_pfp_2) > 0)&& (i_pfp_2 != CandidateMuonIndex)
               ){

              trk_bragg_p_v_tmva = Event->trk_bragg_p_v->at(i_pfp_2);
              trk_bragg_mu_v_tmva = Event->trk_bragg_mu_v->at(i_pfp_2);
              trk_bragg_mip_v_tmva = Event->trk_bragg_mip_v->at(i_pfp_2);
              trk_llr_pid_score_v_tmva = Event->track_llr_pid_score_->at(i_pfp_2);
              trk_score_v_tmva = Event->pfp_track_score_->at(i_pfp_2);
              trk_len_v_tmva = Event->track_length_->at(i_pfp_2);
              trk_sce_end_x_v_tmva = Event->track_endx_->at(i_pfp_2);
              trk_sce_end_y_v_tmva = Event->track_endy_->at(i_pfp_2);
              trk_sce_end_z_v_tmva = Event->track_endz_->at(i_pfp_2);
              tmvaOutput = tmvaReader->EvaluateMVA("BDT");


	      trk_bragg_p_v_tmva_pi = Event->trk_bragg_p_v->at(i_pfp_2);
              trk_bragg_mu_v_tmva_pi = Event->trk_bragg_mu_v->at(i_pfp_2);
              trk_bragg_mip_v_tmva_pi = Event->trk_bragg_mip_v->at(i_pfp_2);
              trk_llr_pid_score_v_tmva_pi = Event->track_llr_pid_score_->at(i_pfp_2);
              trk_score_v_tmva_pi = Event->pfp_track_score_->at(i_pfp_2);
              trk_len_v_tmva_pi = Event->track_length_->at(i_pfp_2);
              trk_sce_end_x_v_tmva_pi = Event->track_endx_->at(i_pfp_2);
              trk_sce_end_y_v_tmva_pi = Event->track_endy_->at(i_pfp_2);
              trk_sce_end_z_v_tmva_pi = Event->track_endz_->at(i_pfp_2);
              tmvaOutput_pi= tmvaReader_pi->EvaluateMVA("BDT");

	      if((!CandidatePionTrackEndContainment_1)) continue;

	if((Event->track_llr_pid_score_->at(i_pfp_2) > 0.1) && (nu_to_track_dist_ib.Mag() <= 4) && ( Event->track_length_->at(i_pfp_2) > 20) 
          && (tmvaOutput    > -0.1) 
          && (tmvaOutput_pi > -0.1)){
                     // && (tmvaOutput    > -0.1)
  

	//	if( Event->pfp_reco_pdg_->at(i_pfp_2) == PI_PLUS){

	//		sel_pioncandidate_tracklike_ = true;

	//	}
		pion_number++;
		CandidatePionIndex = i_pfp_2;

		if(CandidatePionIndex == -1){
			CandidatePionIndex = i_pfp_2;
		}
		else if ((Event->track_llr_pid_score_->at(i_pfp_2) > Event->track_llr_pid_score_->at(CandidatePionIndex))){
                  CandidatePionIndex = i_pfp_2;
                }



	}
	}

}


// std::cout<<"This is fine 9" << std::endl;

if(CandidatePionIndex != -1){

	pion_in_gap = ((Event->pfp_hitsU_->at(CandidatePionIndex)>0) && (Event->pfp_hitsV_->at(CandidatePionIndex)>0)&& 
	(Event->pfp_hitsY_->at(CandidatePionIndex)>0));
	    //TVector3 pion_endpoint(Event->track_endx_->at(CandidatePionIndex),track_endy_->at(CandidatePionIndex),track_endz_->at(CandidatePionIndex));
	double PionTrackEndX = Event->track_endx_->at(CandidatePionIndex);
        double PionTrackEndY = Event->track_endy_->at(CandidatePionIndex);
        double PionTrackEndZ = Event->track_endz_->at(CandidatePionIndex);    
       
        bool CandidatePionTrackEndContainment = point_inside_FV( this->containment_FV(),
        PionTrackEndX, PionTrackEndY, PionTrackEndZ );

	if((CandidatePionTrackEndContainment) && (pion_number ==1)){
		sel_pion_contained = true;
	}
}

if((CandidateMuonIndex!= -1) && (CandidatePionIndex!= -1)){
	    TVector3 MU(Event->track_dirx_->at(CandidateMuonIndex),Event->track_diry_->at(CandidateMuonIndex),Event->track_dirz_->at(CandidateMuonIndex));
	    TVector3 PI(Event->track_dirx_->at(CandidatePionIndex),Event->track_diry_->at(CandidatePionIndex),Event->track_dirz_->at(CandidatePionIndex));
	    mu_pi_opening_angle = MU.Angle(PI);
	    if(mu_pi_opening_angle<2.6) opening_angle_cut = true;
	  }

//Shower cut
//
for (size_t i = 0; i < Event->track_length_->size(); i++) {


if(Event->pfp_generation_->at(i) !=2) continue;

if(Event->pfp_track_score_->at(i) >= 0.5){
              nPrimaryTracks++;

if(Event->track_llr_pid_score_->at(i) > 0.1  )  nonproton++;

}

else{
	      nPrimaryShowers++;
	      shower_index = i;
}
}//for i

//std::cout<<"This is the number of nonprotons " <<nonproton <<std::endl;
//std::cout<<"This is the number of primary tracks "<<nPrimaryTracks <<std::endl;

if(nPrimaryShowers == 1){


TVector3 shower_start (Event->track_startx_->at(shower_index),Event->track_starty_->at(shower_index),Event->track_startz_->at(shower_index));
TVector3 nu_to_shower_dist (shower_start - reco_primary_vtx);

if((Event->pfp_hitsY_->at(shower_index)<50) && (Event->pfp_hitsY_->at(shower_index)>0) && (nu_to_shower_dist.Mag()>10)){

	      shower_cut = true ;
	    }

}

else if (nPrimaryShowers == 0)  shower_cut = true ;
} //gt2 if 

    /*float first_pid_score = Event->track_llr_pid_score_
      ->at( CandidateIndex.at(0) );
    float second_pid_score = Event->track_llr_pid_score_
      ->at( CandidateIndex.at(1) );

    if (first_pid_score > second_pid_score && first_pid_score > 0.8) {
      CandidateMuonIndex = CandidateIndex.at(0);
      CandidateProtonIndex = CandidateIndex.at(1);
    } else {
      CandidateMuonIndex = CandidateIndex.at(1);
      CandidateProtonIndex = CandidateIndex.at(0);
    }

    if ( Event->pfp_reco_pdg_->at(CandidateMuonIndex) == MUON ) {
      sel_muoncandidate_tracklike_ = true;
    }
    if ( Event->pfp_reco_pdg_->at(CandidateProtonIndex) == MUON ) {
      sel_protoncandidate_tracklike_ = true;
    }*/
  



// ======================
  // Neutrino vertex in FV?
  std::cout<<"This is fine 10" << std::endl; 

 sel_nuvertex_contained_ = point_inside_FV( this->reco_FV(),
    Event->nu_vx_,Event->nu_vy_,Event->nu_vz_ );

 sel_MCVertexInFV = point_inside_FV( this->true_FV(),
  Event->mc_nu_vx_, Event->mc_nu_vy_, Event->mc_nu_vz_ );

 std::cout<<" Selection H "<< std::endl;


  // =====/===================================
  // Containment check on the muon and proton
  //
  bool Passed = sel_nuvertex_contained_ && sel_topo_cut_passed_  && sel_muoncandidate_tracklike_ ;// && sel_pion_contained && muon_in_gap && pion_in_gap 
//  && shower_cut && opening_angle_cut&& (nonproton < 4 && nPrimaryTracks <5); //&& sel_nuvertex_contained_ ;//&& sel_MCVertexInFV && sel_nslice_eq_1_ && sel_nuvertex_contained_ && sel_topo_cut_passed_ && sel_muoncandidate_tracklike_&& muon_in_gap && sel_pion_contained  && pion_in_gap && shower_cut && opening_angle_cut && (nonproton < 4 && nPrimaryTracks <5);

  // std::cout<<"This is Passed " << Passed <<std::endl;
  //
  //std::cout<<"Exiting selection" <<std::endl;
  //
  //
  if (Passed) {
    std::cout << "PASSED\n";
} else {
    std::cout << "FAILED: "
              << sel_nuvertex_contained_ << " "
              << sel_topo_cut_passed_ << " "
              << sel_muoncandidate_tracklike_ << " "
          /*    << sel_pion_contained << " "
              << muon_in_gap << " "
              << pion_in_gap << " "
              << shower_cut << " "
              << opening_angle_cut << " "
              << (nonproton < 4 && nPrimaryTracks < 5)
	*/
              << std::endl;
}

std::cout << sel_nuvertex_contained_ << " "
          << sel_topo_cut_passed_ << " "
          << sel_muoncandidate_tracklike_ << " "
           << std::endl;

std::cout<< "Fid vol counter " << sig_truevertex_fv << std::endl;
std::cout<< "sig ccnc counter " << sig_ccnc << std::endl;
std::cout<< "sig numu counter " << sig_numu << std::endl;
std::cout<< "Sig one muon  counter " << sig_one_muon << std::endl;

std::cout<< " muon candidate counter from selection " <<  muon_candidate_counter << std::endl;

std::cout<<"Passed the variable " << Passed <<std::endl;
   return Passed;
  // return false;

   //std::cout<<"This is Passed " << Passed <<std::endl;


// std::cout<<"Exiting selection" <<std::endl; 
 std::cout<<" Selection I "<< std::endl;

 }//selection

void CC1mu1piXp::define_output_branches() {

  set_branch( &sel_nslice_eq_1_, "nslice_eq_1" );
  set_branch( &sel_nuvertex_contained_, "nuvertex_contained_" );
  set_branch( &sel_topo_cut_passed_, "topo_cut_passed" );
  set_branch( &sig_truevertex_in_fv_, "sig_truevertex_in_fv" );
  set_branch( &sig_ccnc_, "sig_ccnc" );
  set_branch( &sig_is_numu_, "sig_is_numu" );
  set_branch( &sig_one_muon_above_thresh_, "sig_one_muon_above_thresh" );
  set_branch( &sig_one_proton_above_thresh_, "sig_one_proton_above_thresh" );
  set_branch( &sig_no_pions_, "sig_no_pions" );
  set_branch( &sig_no_heavy_mesons_, "sig_no_heavy_mesons" );
  set_branch( &sig_mc_n_threshold_muon, "mc_n_threshold_muon" );
  set_branch( &sig_mc_n_threshold_proton, "mc_n_threshold_proton" );
  set_branch( &sig_mc_n_threshold_pion0, "mc_n_threshold_pion0" );
  set_branch( &sig_mc_n_threshold_pionpm, "mc_n_threshold_pionpm" );
  set_branch( &sig_mc_n_heaviermeson, "mc_n_heaviermeson" );
  set_branch( &CandidateMuonIndex, "CandidateMuonIndex" );
  set_branch( &sig_one_charged_pion_, "sig_one_charged_pion" );
  set_branch( &CandidatePionIndex, "CandidatePionIndex" );
  set_branch( &sel_MCVertexInFV, "sel_MCVertexInFV" );
  set_branch( &sig_recovertex_in_fv_, "sig_recovertex_in_fv_" );
  set_branch( &candidate_muon_mom_mcs, "candidate_muon_mom_mcs");
  set_branch( &candidate_muon_mom_true, "candidate_muon_mom_true");
  set_branch( &candidate_muon_mom_range, "candidate_muon_mom_range");
  set_branch( &CandidateMuonTrackEndContainment, "CandidateMuonTrackEndContainment");
  set_branch( &sel_muoncandidate_tracklike_, "sel_muoncandidate_tracklike");
  set_branch( &mu_pi_opening_angle, "mu_pi_opening_angle");
  set_branch( &true_mu_pi_opening_angle, "true_mu_pi_opening_angle");






 // set_branch( &pion_number, "pion_number");
 

}

void CC1mu1piXp::reset() {

  sel_nslice_eq_1_ = false;
  sel_nuvertex_contained_ = false;
  sel_topo_cut_passed_ = false;
  sig_truevertex_in_fv_ = false;
  sig_ccnc_ = false;
  sig_is_numu_ = false;
  sig_one_muon_above_thresh_ = false;
  sig_one_proton_above_thresh_ = false;
  sig_no_pions_ = false;
  sig_no_heavy_mesons_ = false;
  sig_one_charged_pion_ = false;
  sig_no_kaons_ = false;
  sig_mc_n_threshold_muon = BOGUS_INDEX;
  sig_mc_n_threshold_proton = BOGUS_INDEX;
  sig_mc_n_threshold_pion0 = BOGUS_INDEX;
  sig_mc_n_threshold_pionpm = BOGUS_INDEX;
  sig_mc_n_heaviermeson = BOGUS_INDEX;
  sig_mc_n_kaons = BOGUS_INDEX;
  sel_muoncandidate_tracklike_ = false;
  sel_pioncandidate_tracklike_ = false;
  //CandidateMuonIndex = BOGUS_INDEX;
  //CandidatePionIndex = BOGUS_INDEX;
  pion_number = 0;
  sel_pion_contained = false;
  muon_in_gap = false;
  pion_in_gap = false;
  sel_MCVertexInFV = false;
  sig_recovertex_in_fv_ = false;
  shower_cut = false;
  shower_index = BOGUS_INDEX;
  nPrimaryTracks = 0;
  nPrimaryShowers = 0;
  opening_angle_cut = false;
  mu_pi_opening_angle = 0.0;
  true_mu_pi_opening_angle = 0.0;
  nonproton = 0;
  tmvaOutput_mip = 0.0;
  tmvaOutput = 0.0;
  tmvaOutput_pi = 0.0;
  candidate_muon_mom_mcs = 0.0;
  candidate_muon_mom_true = 0.0;
  candidate_muon_mom_range = 0.0;
  truemuonindex = -1;
  CandidateMuonTrackEndContainment = false;
  CandidateMuonIndex= -1;
  CandidatePionIndex = -1;
  TrueCandidateMuonP.SetXYZ(-1.0,-1.1,-1.0);
  TrueCandidatePionP.SetXYZ(-1.0,-1.1,-1.0);
 // sig_truevertex_fv = 0;
 // sig_ccnc = 0;
 // sig_numu = 0;
 // sig_one_muon = 0;

}

void CC1mu1piXp::define_category_map() {
  // Use the shared category map for 1p/2p/Np/Xp
  categ_map_ = CC1muXp_MAP;
}

