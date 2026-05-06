#include <bayeux/dpp/chain_module.h>
#include <bayeux/mctools/base_step_hit.h>
#include <bayeux/mctools/simulated_data.h>
#include <falaise/snemo/datamodels/gg_track_utils.h>
#include <TH2D.h>  // For TH2D
#include <TH1D.h>  // For TH2D
#include <TH3D.h>  // For TH2D
#include <TFile.h> // For TFile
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
  int counter_event_crossed_volume;

  ofstream event_num_file;






// Function to find the intersection point of a line and a plane
geomtools::vector_3d findIntersection(const geomtools::vector_3d& P1, const geomtools::vector_3d& P2, const geomtools::vector_3d& P0, const geomtools::vector_3d& P1_plane, const geomtools::vector_3d& P2_plane) {
    // Calculate the normal vector of the plane
    geomtools::vector_3d v1 = P1_plane - P0;
    geomtools::vector_3d v2 = P2_plane - P0;
    geomtools::vector_3d N = v1.cross(v2);

    // Direction vector of the line
    geomtools::vector_3d lineDir = P2 - P1;
    geomtools::vector_3d w = P1 - P0;

    double t = -(N.dot(w)) / (N.dot(lineDir)); // Calculate the parameter t

    geomtools::vector_3d intersection = P1 + t * lineDir; // Calculate the intersection point

    return intersection;
}

  // Macro to register the module
  DPP_MODULE_REGISTRATION_INTERFACE(falaise_skeleton_module_sd);

};

////////////////////////////////////////////////////////////////////

// Macro to add the module in the global register of data processing modules:
// The module defined by this class 'falaise_skeleton_module_sd' will be registered
// with the label ID 'FalaiseSkeletonModule_SD' (to use in pipeline configuration file)

 
DPP_MODULE_REGISTRATION_IMPLEMENT(falaise_skeleton_module_sd, "FalaiseSkeletonModule_SD")


falaise_skeleton_module_sd::falaise_skeleton_module_sd()
{

  event_num_file.open("true_search_pair_production_sof.txt");
  sd_event_counter = -1;
  counter_event_passed=0;
  current_event=-1;


  
  std::cout << "falaise_skeleton_module_sd::falaise_skeleton_module_sd() called" << std::endl;
}


falaise_skeleton_module_sd::~falaise_skeleton_module_sd()
{

event_num_file.close();
  
  std::cout << "falaise_skeleton_module_sd::~falaise_skeleton_module_sd() called" << std::endl;
}


void falaise_skeleton_module_sd::initialize (const datatools::properties & module_properties, datatools::service_manager &, dpp::module_handle_dict_type &)
{
 // std::cout << "falaise_skeleton_module_sd::initialize() called" << std::endl;

  //open_file_UDD("/sps/nemo/scratch/spratt/analysis/background_studies/simulation_4/sim4_tk_PTD_cut_UDD.root");
 
 //event_num_file.open("n_tracks.txt");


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
      std::cout << "======== no SD bank in event " << sd_event_counter++ << " ========" << std::endl;
      return dpp::base_module::PROCESS_SUCCESS;
    }

  // Retrieve the SD bank  
  const mctools::simulated_data & SD = event.get<mctools::simulated_data>("SD");
 // std::cout << "======== SD bank of event " << sd_event_counter++ << " ========" << std::endl;
  // Calorimeter step hit categories (3 differents labels)
  const std::vector<std::string> calo_hit_categories = {"calo", "xcalo", "gveto"};


/////

  
      if (SD.has_data())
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
           //   cout<<name1<<endl;

          

              // Populate the two highest true energies
            }
        }


////
  


  size_t nb_tracker_step_hits = SD.has_step_hits("__visu.tracks") ? SD.get_step_hits("__visu.tracks").size() : 0;
 // std::cout << "=> " << nb_tracker_step_hits << " 'gg' step hit(s)" << std::endl;



  
geomtools::vector_3d pos_previous_last_hit;
geomtools::vector_3d pos_last_hit;


vector<int> e_plus_track_id;
vector<int> e_minus_track_id;

vector<int> e_plus_passed_track_id;
vector<int> e_minus_passed_track_id;

vector<int> e_plus_parent_track_id;
vector<int> e_minus_parent_track_id;
vector<int> gamma_in_foil_track_id;

bool e_minus_passed=false;
bool e_plus_passed=false;

bool source_foil_hit =false;
bool pair_production= false;
bool event_is_pair_production=false;
bool written_out=false;

int step_hit_counter=0;
bool crossed_volume=false;

double sum_energy_lost=0;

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

 const bool has_material_name = a_step_hit->base_step_hit::has_material_name();

 const std::string material_name = a_step_hit->base_step_hit::get_material_name();


  geomtools::vector_3d pos_previous = a_step_hit->get_position_start();
  geomtools::vector_3d pos = a_step_hit->get_position_stop();

 geomtools::vector_3d mom = a_step_hit->get_momentum_start();
 geomtools::vector_3d mom_stop = a_step_hit->get_momentum_start();


 double energy_lost  =a_step_hit->get_energy_deposit() ;



const int track_id = a_step_hit->get_track_id();

const int parent_track_id = a_step_hit->get_parent_track_id();

//event_num_file<<"event: "<<sd_event_counter<<"   process_name: "<<process_name<<" material name: "<<material_name<<" particle:  "<<name<<"  track_id: "<<track_id<<"   parent track id: "<<parent_track_id<<"   mom: "<<mom<<endl;













//////check gamma in source foil
if (material_name=="bb_source_material.basic" && name=="gamma" && std::find(gamma_in_foil_track_id.begin(), gamma_in_foil_track_id.end(), track_id) == gamma_in_foil_track_id.end()){
gamma_in_foil_track_id.push_back(track_id);


std::cout<<"gamma in foil"<<std::endl;
}


//////check e+ pair produced
if (process_name=="conv" && name =="e+" && std::find(e_plus_track_id.begin(), e_plus_track_id.end(), track_id) != e_plus_track_id.end() && material_name=="bb_source_material.basic"){
e_plus_track_id.push_back(track_id);

std::cout<<"e+ seen"<<std::endl;
}

//////check e- pair produced
if (process_name=="conv" && name =="e+" && std::find(e_minus_track_id.begin(), e_minus_track_id.end(), track_id) != e_minus_track_id.end() && material_name=="bb_source_material.basic"){
e_minus_track_id.push_back(track_id);

std::cout<<"e- seen"<<std::endl;
}





if (process_name=="conv" && name =="e-" && std::find(e_minus_track_id.begin(), e_minus_track_id.end(), track_id) == e_minus_track_id.end() && material_name=="tracking_gas" && e_minus_passed==false){
e_minus_passed_track_id.push_back(track_id);
e_minus_parent_track_id.push_back(parent_track_id);
e_minus_passed=true;


std::cout<<"e- passed"<<std::endl;
}




if (process_name=="conv" && name =="e+" && std::find(e_plus_track_id.begin(), e_plus_track_id.end(), track_id) == e_plus_track_id.end() && material_name=="tracking_gas" && e_plus_passed==false){
e_plus_passed_track_id.push_back(track_id);
e_plus_parent_track_id.push_back(parent_track_id);
e_plus_passed=true;


std::cout<<"e+ passed"<<std::endl;
}







 step_hit_counter+=1;
}


for (int b=0; b<gamma_in_foil_track_id.size(); b++){
 
for (int c=0; c<e_plus_passed_track_id.size(); c++){
  for (int d=0; d<e_minus_passed_track_id.size(); d++){
    
std::cout<<gamma_in_foil_track_id.at(b)<<"  "<<e_plus_parent_track_id.at(c)<<"  "<<e_minus_parent_track_id.at(d)<<std::endl;

if (gamma_in_foil_track_id.at(b)==e_plus_parent_track_id.at(c) && gamma_in_foil_track_id.at(b)==e_minus_parent_track_id.at(d)){

event_num_file<<"event: "<<sd_event_counter<<"   gamma id: "<<gamma_in_foil_track_id.at(b)<<"   e+ id: "<<e_plus_passed_track_id.at(c)<<" e- id: "<<e_minus_passed_track_id.at(d)<<endl;

}

    }
  }


}








  }

  return dpp::base_module::PROCESS_SUCCESS;
}

