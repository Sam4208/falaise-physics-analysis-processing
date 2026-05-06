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
  int neutron_touches_material_event_counter;
  int counter_event_passed;
  int current_event;
  int  sd_passed_events;
  bool sd_calo_details;
  bool sd_tracker_details;
  int counter_event_crossed_volume;
  int counter[6];

  TFile *root_out;
  TFile *root_out2;
  TH3D* all_tracks;
  TH3D* all_tracks_cut;

  TH1D* ke_french;
  TH1D* ke_italian;
  TH1D* ke_mountain;
  TH1D* ke_tunnel;
  TH1D* ke_ceiling;
  TH1D* ke_floor;

  TH2D* hist_french;
  TH2D* hist_italian;
  TH2D* hist_mountain;
  TH2D* hist_tunnel;
  TH2D* hist_ceiling;
  TH2D* hist_floor;

  TH2D* hist_french_pure;
  TH2D* hist_italian_pure;
  TH2D* hist_mountain_pure;
  TH2D* hist_tunnel_pure;
  TH2D* hist_ceiling_pure;
  TH2D* hist_floor_pure;

  TH2D* hist_french_inverted;
  TH2D* hist_italian_inverted;
  TH2D* hist_mountain_inverted;
  TH2D* hist_tunnel_inverted;
  TH2D* hist_ceiling_inverted;
  TH2D* hist_floor_inverted;


  double min_z = -2701;
  double max_z = 3905;
  double min_y = -4800;
  double max_y = 4800;
  double min_x = -3400;
  double max_x = 3400;


  // Function to check if neutron crosses the wall
bool is_neutron_crossing_wall(const geomtools::vector_3d& pos_now, const geomtools::vector_3d& pos_pre, std::string wall) {

if (wall == "french"){
    if ( pos_now.z()>min_z && pos_now.z()<max_z && pos_now.y()>min_y && pos_now.x()>min_x && pos_now.x()<max_x ) {
    if ( pos_pre.z()>min_z && pos_pre.z()<max_z && pos_pre.y()<min_y && pos_pre.x()>min_x && pos_pre.x()<max_x ) {
        return true;
    }}}
if (wall == "italian"){
    if ( pos_now.z()>min_z && pos_now.z()<max_z && pos_now.y()<min_y && pos_now.x()>min_x && pos_now.x()<max_x ) {
    if ( pos_pre.z()>min_z && pos_pre.z()<max_z && pos_pre.y()>min_y && pos_pre.x()>min_x && pos_pre.x()<max_x ) {
        return true;
    }}}
if (wall == "mountain"){
    if ( pos_now.z()>min_z && pos_now.z()<max_z && pos_now.y()>min_y && pos_now.y()<max_y  && pos_now.x()<max_x ) {
    if ( pos_pre.z()>min_z && pos_pre.z()<max_z && pos_pre.y()>min_y && pos_pre.y()<max_y  && pos_pre.x()>max_x ) {
        return true;
    }}}
if (wall == "tunnel"){
    if ( pos_now.z()>min_z && pos_now.z()<max_z && pos_now.y()>min_y && pos_now.y()<max_y  && pos_now.x()>min_x) {
    if ( pos_pre.z()>min_z && pos_pre.z()<max_z && pos_pre.y()>min_y && pos_pre.y()<max_y  && pos_pre.x()<min_x ) {
        return true;
    }}}
if (wall == "ceiling"){
    if ( pos_now.z()<max_z && pos_now.y()>min_y && pos_now.y()<max_y && pos_now.x()>min_x  && pos_now.x()<max_x ) {
    if ( pos_pre.z()>max_z && pos_pre.y()>min_y && pos_pre.y()<max_y && pos_pre.x()>min_x  && pos_pre.x()<max_x ) {
        return true;
    }}}

if (wall == "floor"){
    if ( pos_now.z()>min_z && pos_now.y()>min_y && pos_now.y()<max_y && pos_now.x()>min_x && pos_now.x()<max_x ) {
    if ( pos_pre.z()<min_z && pos_pre.y()>min_y && pos_pre.y()<max_y && pos_pre.x()>min_x && pos_pre.x()<max_x ) {
        return true;
    }}}



    return false;
}


bool is_neutron_crossing_wall_inverted(const geomtools::vector_3d& pos_now, const geomtools::vector_3d& pos_pre, std::string wall) {

if (wall == "french"){
    if ( pos_now.z()>min_z && pos_now.z()<max_z && pos_now.y()>min_y && pos_now.x()>min_x && pos_now.x()<max_x ) {
    if ( pos_pre.z()>min_z && pos_pre.z()<max_z && pos_pre.y()<min_y && pos_pre.x()>min_x && pos_pre.x()<max_x ) {
        return true;
    }}}
if (wall == "italian"){
    if ( pos_now.z()>min_z && pos_now.z()<max_z && pos_now.y()<min_y && pos_now.x()>min_x && pos_now.x()<max_x ) {
    if ( pos_pre.z()>min_z && pos_pre.z()<max_z && pos_pre.y()>min_y && pos_pre.x()>min_x && pos_pre.x()<max_x ) {
        return true;
    }}}
if (wall == "mountain"){
    if ( pos_now.z()>min_z && pos_now.z()<max_z && pos_now.y()>min_y && pos_now.y()<max_y  && pos_now.x()<max_x ) {
    if ( pos_pre.z()>min_z && pos_pre.z()<max_z && pos_pre.y()>min_y && pos_pre.y()<max_y  && pos_pre.x()>max_x ) {
        return true;
    }}}
if (wall == "tunnel"){
    if ( pos_now.z()>min_z && pos_now.z()<max_z && pos_now.y()>min_y && pos_now.y()<max_y  && pos_now.x()>max_x) {
    if ( pos_pre.z()>min_z && pos_pre.z()<max_z && pos_pre.y()>min_y && pos_pre.y()<max_y  && pos_pre.x()<max_x ) {
        return true;
    }}}
if (wall == "ceiling"){
    if ( pos_now.z()<max_z && pos_now.y()>min_y && pos_now.y()<max_y && pos_now.x()>min_x  && pos_now.x()<max_x ) {
    if ( pos_pre.z()>max_z && pos_pre.y()>min_y && pos_pre.y()<max_y && pos_pre.x()>min_x  && pos_pre.x()<max_x ) {
        return true;
    }}}

if (wall == "floor"){
    if ( pos_now.z()>min_z && pos_now.y()>min_y && pos_now.y()<max_y && pos_now.x()>min_x && pos_now.x()<max_x ) {
    if ( pos_pre.z()<min_z && pos_pre.y()>min_y && pos_pre.y()<max_y && pos_pre.x()>min_x && pos_pre.x()<max_x ) {
        return true;
    }}}



    return false;
}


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

  sd_event_counter = 0;
  neutron_touches_material_event_counter=0;
  counter_event_passed=0;
  current_event=-1;
  root_out = new TFile("neutron_tracks_info.root", "RECREATE");
  root_out2 = new TFile("neutron_tracks_info_high_stat.root", "RECREATE");

  hist_french = new TH2D("hist_french", "Intersection Points", 100, -5000, 5000, 100, -5000, 5000);
  hist_italian = new TH2D("hist_italian", "Intersection Points",100, -5000, 5000, 100, -5000, 5000);
  hist_mountain = new TH2D("hist_mountain", "Intersection Points", 100, -5000, 5000, 100, -5000, 5000);
  hist_tunnel = new TH2D("hist_tunnel", "Intersection Points", 100, -5000, 5000, 100, -5000, 5000);
  hist_ceiling = new TH2D("hist_ceiling", "Intersection Points",100, -5000, 5000, 100, -5000, 5000);
  hist_floor = new TH2D("hist_floor", "Intersection Points",100, -5000, 5000, 100, -5000, 5000);

  hist_french_pure = new TH2D("hist_french_pure", "Intersection Points", 100, -5000, 5000, 100, -5000, 5000);
  hist_italian_pure = new TH2D("hist_italian_pure", "Intersection Points", 100, -5000, 5000, 100, -5000, 5000);
  hist_mountain_pure = new TH2D("hist_mountain_pure", "Intersection Points", 100, -5000, 5000, 100, -5000, 5000);
  hist_tunnel_pure = new TH2D("hist_tunnel_pure", "Intersection Points",100, -5000, 5000, 100, -5000, 5000);
  hist_ceiling_pure = new TH2D("hist_ceiling_pure", "Intersection Points",100, -5000, 5000, 100, -5000, 5000);
  hist_floor_pure = new TH2D("hist_floor_pure", "Intersection Points",100, -5000, 5000, 100, -5000, 5000);

  hist_french_inverted = new TH2D("hist_french_inverted", "Intersection Points", 100, -5000, 5000, 100, -5000, 5000);
  hist_italian_inverted = new TH2D("hist_italian_inverted", "Intersection Points", 100, -5000, 5000, 100, -5000, 5000);
  hist_mountain_inverted = new TH2D("hist_mountain_inverted", "Intersection Points", 100, -5000, 5000, 100, -5000, 5000);
  hist_tunnel_inverted = new TH2D("hist_tunnel_inverted", "Intersection Points",100, -5000, 5000, 100, -5000, 5000);
  hist_ceiling_inverted = new TH2D("hist_ceiling_inverted", "Intersection Points",100, -5000, 5000, 100, -5000, 5000);
  hist_floor_inverted = new TH2D("hist_floor_inverted", "Intersection Points", 100, -5000, 5000, 100, -5000, 5000);
  
  all_tracks = new TH3D("all_tracks", "Intersection Points", 200, -5000, 5000, 200, -5000, 5000, 200, -5000, 5000);
  all_tracks_cut = new TH3D("all_tracks_cut", "Intersection Points", 200, -5000, 5000, 200, -5000, 5000, 200, -5000, 5000);

  ke_french = new TH1D("ke_french", "ke_french Points", 1000, 0, 0.5);
  ke_italian = new TH1D("ke_italian", "ke_italian Points", 1000, 0, 0.5);
  ke_mountain = new TH1D("ke_mountain", "ke_mountain Points", 1000, 0, 0.5);
  ke_tunnel = new TH1D("ke_tunnel", "ke_tunnel Points", 1000, 0, 0.5);
  ke_ceiling = new TH1D("ke_ceiling", "ke_ceiling Points", 1000, 0, 0.5);
  ke_floor = new TH1D("ke_floor", "ke_floor Points", 1000, 0, 0.5);

   for (int i = 0; i < 6; ++i) {
        counter[i] = 0;
    }
  counter_event_crossed_volume=0;

  std::cout << "falaise_skeleton_module_sd::falaise_skeleton_module_sd() called" << std::endl;
}


falaise_skeleton_module_sd::~falaise_skeleton_module_sd()
{

  root_out2->cd();

  hist_french->Write();
  hist_italian->Write();
  hist_mountain->Write(); 
  hist_tunnel->Write(); 
  hist_ceiling->Write(); 
  hist_floor->Write(); 

  hist_french_pure->Write(); 
  hist_italian_pure->Write();
  hist_mountain_pure->Write();
  hist_tunnel_pure->Write(); 
  hist_ceiling_pure->Write(); 
  hist_floor_pure->Write(); 

  hist_french_inverted->Write();
  hist_italian_inverted->Write(); 
  hist_mountain_inverted->Write(); 
  hist_tunnel_inverted->Write();
  hist_ceiling_inverted->Write(); 
  hist_floor_inverted->Write(); 
  all_tracks->Write(); 
  all_tracks_cut->Write(); 

  ke_french->Write();
  ke_italian->Write();
  ke_mountain->Write();
  ke_tunnel->Write();
  ke_ceiling->Write();
  ke_floor->Write();
  
  root_out2->Close();
  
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


    if (sd_event_counter==1500000) {
  root_out->cd();

  hist_french->Write();
  hist_italian->Write();
  hist_mountain->Write(); 
  hist_tunnel->Write(); 
  hist_ceiling->Write(); 
  hist_floor->Write(); 

  hist_french_pure->Write(); 
  hist_italian_pure->Write();
  hist_mountain_pure->Write();
  hist_italian_pure->Write(); 
  hist_ceiling_pure->Write(); 
  hist_floor_pure->Write(); 

  hist_french_inverted->Write();
  hist_italian_inverted->Write(); 
  hist_mountain_inverted->Write(); 
  hist_italian_inverted->Write();
  hist_ceiling_inverted->Write(); 
  hist_floor_inverted->Write(); 
  all_tracks->Write(); 
  all_tracks_cut->Write(); 

  ke_french->Write();
  ke_italian->Write();
  ke_mountain->Write();
  ke_tunnel->Write();
  ke_ceiling->Write();
  ke_floor->Write();
  
  root_out->Close();
    }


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
              cout<<name1<<endl;

              for (int n=0;n<1000;n++){
              all_tracks->Fill(trueVertexX, trueVertexY, trueVertexZ);}

              // Populate the two highest true energies
            }
        }


////
  


  size_t nb_tracker_step_hits = SD.has_step_hits("__visu.tracks") ? SD.get_step_hits("__visu.tracks").size() : 0;
 // std::cout << "=> " << nb_tracker_step_hits << " 'gg' step hit(s)" << std::endl;



  
geomtools::vector_3d pos_previous_last_hit;
geomtools::vector_3d pos_last_hit;

int step_hit_counter=0;
bool crossed_volume=false;
bool crossed[6]={false,false,false,false,false,false};

double sum_energy_lost=0;

bool neutron_touches_material=false;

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


if (name=="neutron"){

if (has_material_name==true){

  if (material_name!="lab_air" && material_name!="vacuum" && neutron_touches_material==false){

  std::cout<<"matieral: "<<material_name<<std::endl;
  neutron_touches_material=true;
  neutron_touches_material_event_counter+=1;

}}






sum_energy_lost+=energy_lost;



if (crossed[0]!=true && is_neutron_crossing_wall(pos, pos_previous, "french")){

// Define two points on the line
    geomtools::vector_3d P1=pos;
    geomtools::vector_3d P2=pos_previous;

// Define three points on the plane
    geomtools::vector_3d P0(min_x, min_y, min_z);
    geomtools::vector_3d P2_plane(max_x, min_y, min_z);
    geomtools::vector_3d P1_plane(max_x, min_y, max_z);

   geomtools::vector_3d intersection = findIntersection(P1, P2, P0, P1_plane, P2_plane);

    // Fill the histogram with the intersection points
    hist_french->Fill(intersection.x(), intersection.z());
    cout<<intersection.y()<<endl;

    


crossed[0]=true;
if (crossed_volume==false){

   hist_french_pure->Fill(intersection.x(), intersection.z());

ke_french->Fill(sum_energy_lost);
 counter[0]+=1;
 
 }}

 if (is_neutron_crossing_wall_inverted(pos, pos_previous, "french")){
  // Define two points on the line
    geomtools::vector_3d P1=pos;
    geomtools::vector_3d P2=pos_previous;

// Define three points on the plane
    geomtools::vector_3d P0(min_x, min_y, min_z);
    geomtools::vector_3d P2_plane(max_x, min_y, min_z);
    geomtools::vector_3d P1_plane(max_x, min_y, max_z);

   geomtools::vector_3d intersection = findIntersection(P1, P2, P0, P1_plane, P2_plane);
   hist_french_inverted->Fill(intersection.x(), intersection.z());
}














if (crossed[1]!=true && is_neutron_crossing_wall(pos, pos_previous, "italian")){

 crossed[1]=true;

 // Define two points on the line
    geomtools::vector_3d P1=pos;
    geomtools::vector_3d P2=pos_previous;

// Define three points on the plane
    geomtools::vector_3d P0(min_x, max_y, min_z);
    geomtools::vector_3d P2_plane(max_x, max_y, min_z);
    geomtools::vector_3d P1_plane(max_x, max_y, max_y);

   geomtools::vector_3d intersection = findIntersection(P1, P2, P0, P1_plane, P2_plane);

    // Fill the histogram with the intersection points
    hist_italian->Fill(intersection.x(), intersection.z());
    cout<<intersection.y()<<endl;

    

if (crossed_volume==false){
 hist_italian_pure->Fill(intersection.x(), intersection.z());
 counter[1]+=1;
 ke_italian->Fill(sum_energy_lost);
 }}


if ( is_neutron_crossing_wall_inverted(pos, pos_previous, "italian")){

 // Define two points on the line
    geomtools::vector_3d P1=pos;
    geomtools::vector_3d P2=pos_previous;

// Define three points on the plane
    geomtools::vector_3d P0(min_x, max_y, min_z);
    geomtools::vector_3d P2_plane(max_x, max_y, min_z);
    geomtools::vector_3d P1_plane(max_x, max_y, max_y);

   geomtools::vector_3d intersection = findIntersection(P1, P2, P0, P1_plane, P2_plane);

    // Fill the histogram with the intersection points
    hist_italian_inverted->Fill(intersection.x(), intersection.z());
    cout<<intersection.y()<<endl;

}


























if (crossed[2]!=true && is_neutron_crossing_wall(pos, pos_previous, "mountain")){

  crossed[2]=true;

  // Define two points on the line
    geomtools::vector_3d P1=pos;
    geomtools::vector_3d P2=pos_previous;

// Define three points on the plane
    geomtools::vector_3d P0(max_x, min_y, min_z);
    geomtools::vector_3d P2_plane(max_x, min_y, max_z);
    geomtools::vector_3d P1_plane(max_x, max_y, max_z);

    geomtools::vector_3d intersection = findIntersection(P1, P2, P0, P1_plane, P2_plane);

    // Fill the histogram with the intersection points
    hist_mountain->Fill(intersection.y(), intersection.z());
    cout<<intersection.x()<<endl;

    


if (crossed_volume==false){
  hist_mountain_pure->Fill(intersection.y(), intersection.z());
    counter[2]+=1;
    ke_mountain->Fill(sum_energy_lost);

}}


if (is_neutron_crossing_wall_inverted(pos, pos_previous, "mountain")){

  // Define two points on the line
    geomtools::vector_3d P1=pos;
    geomtools::vector_3d P2=pos_previous;

// Define three points on the plane
    geomtools::vector_3d P0(max_x, min_y, min_z);
    geomtools::vector_3d P2_plane(max_x, min_y, max_z);
    geomtools::vector_3d P1_plane(max_x, max_y, max_z);

    geomtools::vector_3d intersection = findIntersection(P1, P2, P0, P1_plane, P2_plane);

    // Fill the histogram with the intersection points
    hist_mountain_inverted->Fill(intersection.y(), intersection.z());

}



























if (crossed[3]!=true && is_neutron_crossing_wall(pos, pos_previous, "tunnel")){
  
  crossed[3]=true;

   // Define two points on the line
    geomtools::vector_3d P1=pos;
    geomtools::vector_3d P2=pos_previous;

// Define three points on the plane
    geomtools::vector_3d P0(min_x, min_y, min_z);
    geomtools::vector_3d P2_plane(min_x, min_y, max_z);
    geomtools::vector_3d P1_plane(min_x, max_y, max_z);

    geomtools::vector_3d intersection = findIntersection(P1, P2, P0, P1_plane, P2_plane);

    // Fill the histogram with the intersection points
    hist_tunnel->Fill(intersection.y(), intersection.z());
    cout<<intersection.x()<<endl;

    

  if (crossed_volume==false){
counter[3]+=1;
hist_tunnel_pure->Fill(intersection.y(), intersection.z());
ke_tunnel->Fill(sum_energy_lost);
  }
}

if (is_neutron_crossing_wall_inverted(pos, pos_previous, "tunnel")){
  
   // Define two points on the line
    geomtools::vector_3d P1=pos;
    geomtools::vector_3d P2=pos_previous;

// Define three points on the plane
    geomtools::vector_3d P0(min_x, min_y, min_z);
    geomtools::vector_3d P2_plane(min_x, min_y, max_z);
    geomtools::vector_3d P1_plane(min_x, max_y, max_z);

    geomtools::vector_3d intersection = findIntersection(P1, P2, P0, P1_plane, P2_plane);

    // Fill the histogram with the intersection points
    hist_tunnel_inverted->Fill(intersection.y(), intersection.z());

}





























if (crossed[4]!=true && is_neutron_crossing_wall(pos, pos_previous, "ceiling")){

  crossed[4]=true;

    // Define two points on the line
    geomtools::vector_3d P1=pos;
    geomtools::vector_3d P2=pos_previous;

// Define three points on the plane
    geomtools::vector_3d P0(min_x, min_y, max_z);
    geomtools::vector_3d P2_plane(max_x, min_y, max_z);
    geomtools::vector_3d P1_plane(min_x, max_y, max_z);

    geomtools::vector_3d intersection = findIntersection(P1, P2, P0, P1_plane, P2_plane);

    // Fill the histogram with the intersection points
    hist_ceiling->Fill(intersection.x(), intersection.y());


    

   if (crossed_volume==false){
  counter[4]+=1;
  hist_ceiling_pure->Fill(intersection.x(), intersection.y());
  ke_ceiling->Fill(sum_energy_lost);
   }
}


if (is_neutron_crossing_wall_inverted(pos, pos_previous, "ceiling")){

    // Define two points on the line
    geomtools::vector_3d P1=pos;
    geomtools::vector_3d P2=pos_previous;

// Define three points on the plane
    geomtools::vector_3d P0(min_x, min_y, max_z);
    geomtools::vector_3d P2_plane(max_x, min_y, max_z);
    geomtools::vector_3d P1_plane(min_x, max_y, max_z);

    geomtools::vector_3d intersection = findIntersection(P1, P2, P0, P1_plane, P2_plane);

    // Fill the histogram with the intersection points
    hist_ceiling_inverted->Fill(intersection.x(), intersection.y());

}

























if (crossed[5]!=true && is_neutron_crossing_wall(pos, pos_previous, "floor")){

  crossed[5]=true;

    // Define two points on the line
    geomtools::vector_3d P1=pos;
    geomtools::vector_3d P2=pos_previous;

// Define three points on the plane
    geomtools::vector_3d P0(min_x, min_y, min_z);
    geomtools::vector_3d P2_plane(max_x, min_y, min_z);
    geomtools::vector_3d P1_plane(min_x, max_y, min_z);

    geomtools::vector_3d intersection = findIntersection(P1, P2, P0, P1_plane, P2_plane);

    // Fill the histogram with the intersection points
    hist_floor->Fill(intersection.x(), intersection.y());

    

   if (crossed_volume==false){
  counter[5]+=1;
  hist_floor_pure->Fill(intersection.x(), intersection.y());
  ke_floor->Fill(sum_energy_lost);
   }
}

if (is_neutron_crossing_wall_inverted(pos, pos_previous, "floor")){

    // Define two points on the line
    geomtools::vector_3d P1=pos;
    geomtools::vector_3d P2=pos_previous;

// Define three points on the plane
    geomtools::vector_3d P0(min_x, min_y, min_z);
    geomtools::vector_3d P2_plane(max_x, min_y, min_z);
    geomtools::vector_3d P1_plane(min_x, max_y, min_z);

    geomtools::vector_3d intersection = findIntersection(P1, P2, P0, P1_plane, P2_plane);

    // Fill the histogram with the intersection points
    hist_floor_inverted->Fill(intersection.x(), intersection.y());

}






















 if (pos.z()>min_z && pos.z()<max_z && pos.y()>min_y && pos.y()<max_y && pos.x()>min_x && pos.x()<max_x && crossed_volume==false){
 counter_event_crossed_volume+=1;
 crossed_volume=true;
 }



if (pos.z()>min_z && pos.z()<max_z && pos.y()>min_y && pos.y()<max_y && pos.x()>min_x && pos.x()<max_x){
 all_tracks_cut->Fill(pos.x(), pos.y(), pos.z());
 }

 all_tracks->Fill(pos.x(), pos.y(), pos.z());


if (step_hit_counter==1){

  for (int n=0;n<1000;n++){
      all_tracks->Fill(pos.x(), pos.y(), pos.z());}
}


//if (sd_event_counter>1){
// cout<<"pos pre: "<<pos_previous<<"   p la: "<<pos<<endl;
// cout<<"pos las: "<<pos_previous_last_hit<<"   p la: "<<pos_last_hit<<endl;}

 pos_previous_last_hit=pos_previous;
 pos_last_hit=pos;
 step_hit_counter+=1;
}

  }}

double area1= (3.900+2.800)*(3.300+3.400);
double area2= (3.900+2.800)*(3.300+3.400);
double area3= (3.900+2.800)*(4.800+4.800);
double area4= (3.900+2.800)*(4.800+4.800);
double area5= (3.300+3.400)*(4.800+4.800);

double ratio_volume = 100*static_cast<double>(counter_event_crossed_volume) / sd_event_counter;
double ratio_1 =100* static_cast<double>(counter[0]) / (sd_event_counter);
double ratio_2 =100* static_cast<double>(counter[1]) / (sd_event_counter);
double ratio_3 = 100*static_cast<double>(counter[2]) / (sd_event_counter);
double ratio_4 = 100*static_cast<double>(counter[3]) / (sd_event_counter);
double ratio_5 =100* static_cast<double>(counter[4]) / (sd_event_counter);
double ratio_6 =100* static_cast<double>(counter[5]) / (sd_event_counter);

cout<<"Event: "<<sd_event_counter<<"   Volume: "<<ratio_volume<<"%   mountain: "<<ratio_1<<"%   tunnel: "<<ratio_2<<"%   french: "<<ratio_3<<"%   italian: "<<ratio_4<<"%   ceiling: "<<ratio_5<<"   floor: "<<ratio_6<<endl;
cout<<"mountain tunnel flux ratio: "<<ratio_1/ratio_3<<endl;
cout<<"mountain tunnel number ratio: "<<static_cast<double>(counter[0])/static_cast<double>(counter[2])<<endl;
cout<<"neutron_touches_material_ratio: "<<static_cast<double>(neutron_touches_material_event_counter)/static_cast<double>(sd_event_counter)<<"   "<<sd_event_counter-neutron_touches_material_event_counter<<endl;

  return dpp::base_module::PROCESS_SUCCESS;
}

