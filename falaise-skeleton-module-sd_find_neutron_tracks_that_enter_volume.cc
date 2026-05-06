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
  int counter_event_passed;
  int current_event;
  int  sd_passed_events;
  bool sd_calo_details;
  bool sd_tracker_details;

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
  std::cout << "falaise_skeleton_module_sd::falaise_skeleton_module_sd() called" << std::endl;
}


falaise_skeleton_module_sd::~falaise_skeleton_module_sd()
{
  std::cout << "falaise_skeleton_module_sd::~falaise_skeleton_module_sd() called" << std::endl;
}


void falaise_skeleton_module_sd::initialize (const datatools::properties & module_properties, datatools::service_manager &, dpp::module_handle_dict_type &)
{
 // std::cout << "falaise_skeleton_module_sd::initialize() called" << std::endl;

  //open_file_UDD("/sps/nemo/scratch/spratt/analysis/background_studies/simulation_4/sim4_tk_PTD_cut_UDD.root");
 
 //event_num_file.open("n_tracks.txt");
  sd_event_counter = 0;
  counter_event_passed=0;
  current_event=-1;

  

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


  int ep_counter=0;
int em_counter=0;
 double counter_ncap=0;
 bool event_passed_already=false;

 sd_event_counter+=1;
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


/////

  
      if (  SD.has_data())
        {
         double trueVertexX = SD.get_vertex().x();
         double trueVertexY = SD.get_vertex().y();
         double trueVertexZ= SD.get_vertex().z();
          mctools::simulated_data::primary_event_type primaryEvent=SD.get_primary_event ();
       //   cout<<trueVertexX<<" "<<trueVertexY<<" "<<trueVertexZ<<endl;
          for (size_t i=0;i<primaryEvent.get_number_of_particles();++i)// should be 2 particles for 0nubb
            {
              genbb::primary_particle trueParticle= primaryEvent.get_particle(i);
              const std::string name1 = trueParticle.get_particle_label();
              double energy=trueParticle.get_kinetic_energy();
              double type=trueParticle.get_type();
              cout<<name1<<endl;
              // Populate the two highest true energies
            }
        }


////
  


  size_t nb_tracker_step_hits = SD.has_step_hits("__visu.tracks") ? SD.get_step_hits("__visu.tracks").size() : 0;
 // std::cout << "=> " << nb_tracker_step_hits << " 'gg' step hit(s)" << std::endl;



  

  if ( (nb_tracker_step_hits > 0))
    {
      // Browse the tracker step hits
      for (const auto & a_step_hit : SD.get_step_hits("__visu.tracks"))
	{
	 
	  const std::string name = a_step_hit->get_particle_name();

    //int cell_num = nb_tracker_step_hits->get_track_id();

  const std::string process_name = a_step_hit->get_creator_process_name();

 const bool has_process = a_step_hit->has_creator_process_name();

 const std::string volume_name  = a_step_hit->get_g4_volume_name();

  const geomtools::vector_3d pos = a_step_hit->get_position_stop();















if (name=="neutron"){

 //std::cout<<sd_event_counter<<" "<<has_process<<" "<<process_name<<" "<<name<<" "<<pos<< "\n"<<std::endl;;
//cout<<pos.x()<<" "<<pos.y()<<" "<<pos.z()<<endl;

 if (pos.z()<-2800 && pos.z()>-4999 && event_passed_already==false){
 counter_event_passed+=1;
 event_passed_already=true;
 }

 if (pos.z()>-2800 && pos.z()<3900 && pos.y()>-4800 && pos.y()<4800 && pos.x()>-3300 && pos.x()<3400 && event_passed_already==false){
 counter_event_passed+=1;
 event_passed_already=true;
 }

}

  }}

cout<<counter_event_passed<<"      "<<   sd_event_counter<<"    ratio: "<<counter_event_passed/sd_event_counter<<endl;

  return dpp::base_module::PROCESS_SUCCESS;
}

