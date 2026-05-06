#include <bayeux/dpp/chain_module.h>
#include <bayeux/mctools/base_step_hit.h>
#include <bayeux/mctools/simulated_data.h>

#include <falaise/snemo/datamodels/gg_track_utils.h>

#include <iostream>
#include <fstream>
using namespace std;
//#include "/sps/nemo/scratch/spratt/analysis/running_files/analysis_functions.C"

class falaise_skeleton_module_sd : public dpp::chain_module
{

public:
  // Constructor
  falaise_skeleton_module_sd();

  // Destructor
  virtual ~falaise_skeleton_module_sd();

  // Initialisation function
  virtual void initialize (const datatools::properties &,
                           datatools::service_manager &,
			   dpp::module_handle_dict_type &);

  // Event processing function
  dpp::chain_module::process_status process (datatools::things & event);
  
private:
  int  sd_event_counter;
  int  sd_passed_events;
  bool sd_calo_details;
  bool sd_tracker_details;

  TFile* root_out;
  TH2D* hist_epem;

  // Macro to register the module
  DPP_MODULE_REGISTRATION_INTERFACE(falaise_skeleton_module_sd);

};

////////////////////////////////////////////////////////////////////

// Macro to add the module in the global register of data processing modules:
// The module defined by this class 'falaise_skeleton_module_sd' will be registered
// with the label ID 'FalaiseSkeletonModule_SD' (to use in pipeline configuration file)
ofstream event_num_file;
 
DPP_MODULE_REGISTRATION_IMPLEMENT(falaise_skeleton_module_sd, "FalaiseSkeletonModule_SD")


falaise_skeleton_module_sd::falaise_skeleton_module_sd()
{
  root_out = new TFile("epem_data.root", "RECREATE");
  hist_epem = new TH2D("e- vs e+", "Intersection Points", 500, 0, 200, 500, 0, 200);

  std::cout << "falaise_skeleton_module_sd::falaise_skeleton_module_sd() called" << std::endl;
}


falaise_skeleton_module_sd::~falaise_skeleton_module_sd()
{
  std::cout << "falaise_skeleton_module_sd::~falaise_skeleton_module_sd() called" << std::endl;
  root_out->cd();
  hist_epem->Write();
  root_out->Close();

}


void falaise_skeleton_module_sd::initialize (const datatools::properties & module_properties, datatools::service_manager &, dpp::module_handle_dict_type &)
{
 // std::cout << "falaise_skeleton_module_sd::initialize() called" << std::endl;

  //open_file_UDD("/sps/nemo/scratch/spratt/analysis/background_studies/simulation_4/sim4_tk_PTD_cut_UDD.root");
 
  event_num_file.open("electron_position_events.txt");
  sd_event_counter = 0;
  event_num_file.open("neutron_capture_event_list.txt");

  if ( module_properties.has_key("calo_details"))
    sd_calo_details = module_properties.fetch_boolean("calo_details");
  else sd_calo_details = false;

  if ( module_properties.has_key("tracker_details"))
    sd_tracker_details = module_properties.fetch_boolean("tracker_details");
  else sd_tracker_details = false;

  this->_set_initialized(true);
}

dpp::chain_module::process_status falaise_skeleton_module_sd::process (datatools::things & event)
{

  sd_event_counter+=1;
  int event_step=0;

  //cout<<sd_event_counter<<endl;
  // Skip processing if SD bank is not present
  if (!event.has("SD"))
    {
    //  std::cout << "======== no SD bank in event " << sd_event_counter++ << " ========" << std::endl;
      return dpp::base_module::PROCESS_SUCCESS;
    }

  // Retrieve the SD bank  
  const mctools::simulated_data & SD = event.get<mctools::simulated_data>("SD");
 // std::cout << "======== SD bank of event " << sd_event_counter++ << " ========" << std::endl;
  // Calorimeter step hit categories (3 differents labels)
  const std::vector<std::string> calo_hit_categories = {"calo", "xcalo", "gveto"};



  


  size_t nb_tracker_step_hits = SD.has_step_hits("gg") ? SD.get_step_hits("gg").size() : 0;
 // std::cout << "=> " << nb_tracker_step_hits << " 'gg' step hit(s)" << std::endl;
int current_event=0;
  int ep_counter=0;
int em_counter=0;


  

  if (sd_tracker_details && (nb_tracker_step_hits > 0))
    {
      // Browse the tracker step hits
      for (const auto & a_step_hit : SD.get_step_hits("gg"))
	{
	 
	  const std::string name = a_step_hit->get_particle_name();
    //int cell_num = nb_tracker_step_hits->get_track_id();

  const std::string process_name = a_step_hit->get_creator_process_name();

 const std::string volume_name  = a_step_hit->get_g4_volume_name();





    if (name=="e+"){
    ep_counter+=1;


                }

    
    if (name=="e-"){
    em_counter+=1;
                }

if (ep_counter>5 && em_counter>5){
if (sd_event_counter!=current_event){
   //  cout<<cell_num<<endl;
     sd_passed_events+=1;
     current_event=sd_event_counter;
   //  cout<<sd_event_counter<<"    e+ "<<ep_counter<<"    e- "<<em_counter<<endl;
   
       event_num_file<<sd_event_counter<<"  e+: "<<ep_counter<<"  e-: "<<em_counter<< "\n";

    //   cout<<"Process name:  "<<process_name<<"    volume_name   "<<volume_name<<endl;
    // save_event_UDD(sd_event_counter-1,"/sps/nemo/scratch/spratt/analysis/background_studies/simulation_4/event_plots/");



  }}}}

if (ep_counter>1){
  hist_epem->Fill(em_counter, ep_counter);}

 // cout<<"Passed events: "<<sd_passed_events<<endl;

  return dpp::base_module::PROCESS_SUCCESS;
}

