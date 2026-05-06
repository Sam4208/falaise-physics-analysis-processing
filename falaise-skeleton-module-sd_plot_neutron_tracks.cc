#include <bayeux/dpp/chain_module.h>
#include <bayeux/mctools/base_step_hit.h>
#include <bayeux/mctools/simulated_data.h>

#include <falaise/snemo/datamodels/gg_track_utils.h>

#include <iostream>
#include <fstream>
#include <TFile.h>
#include <TH2D.h>
#include <TCanvas.h>
#include <TGraph.h>
#include <cmath>
using namespace std;

class falaise_skeleton_module_sd : public dpp::chain_module
{
public:
    falaise_skeleton_module_sd();
    virtual ~falaise_skeleton_module_sd();

    virtual void initialize(const datatools::properties&,
                            datatools::service_manager&,
                            dpp::module_handle_dict_type&);
    
    dpp::chain_module::process_status process(datatools::things& event);

private:
    int sd_event_counter;  // Event counter
    int counter_event_passed;
    int current_event;
    int sd_passed_events;
    bool sd_calo_details;
    bool sd_tracker_details;

    TFile* root_file;
    vector<TH2D*> histograms_xy;  // Vector of 2D histograms for x-y plane, one for each z range
    vector<TH2D*> histograms_xz;  // Vector of 2D histograms for x-z plane
    vector<TH2D*> histograms_zy;  // Vector of 2D histograms for z-y plane
    const double z_min = -6000.0; // Minimum z value
    const double z_max = 6000.0;  // Maximum z value
    const double z_step = 100.0;  // Step size (100 cm)
    const int max_events = 1000000; // Maximum events to process
    
    DPP_MODULE_REGISTRATION_INTERFACE(falaise_skeleton_module_sd);
};

DPP_MODULE_REGISTRATION_IMPLEMENT(falaise_skeleton_module_sd, "FalaiseSkeletonModule_SD");

falaise_skeleton_module_sd::falaise_skeleton_module_sd() : root_file(nullptr)
{
    std::cout << "falaise_skeleton_module_sd::falaise_skeleton_module_sd() called" << std::endl;
}

falaise_skeleton_module_sd::~falaise_skeleton_module_sd()
{
    std::cout << "falaise_skeleton_module_sd::~falaise_skeleton_module_sd() called" << std::endl;
    
    // Ensure that all histograms are written to the ROOT file before closing
    if (root_file) {
        for (auto& hist : histograms_xy) {
            hist->Write();
        }
        for (auto& hist : histograms_xz) {
            hist->Write();
        }
        for (auto& hist : histograms_zy) {
            hist->Write();
        }

        // Close the ROOT file
        root_file->Close();
        std::cout << "ROOT file closed successfully" << std::endl;
        delete root_file;
    }
}

void falaise_skeleton_module_sd::initialize(const datatools::properties& module_properties, 
                                            datatools::service_manager&, 
                                            dpp::module_handle_dict_type&) 
{
    std::cout << "falaise_skeleton_module_sd::initialize() called" << std::endl;

    // Initialize event counters
    sd_event_counter = 0;
    counter_event_passed = 0;
    current_event = -1;
    sd_passed_events = 0;

    // Initialize ROOT file for saving histograms
    root_file = new TFile("event_histograms_z_ranges.root", "RECREATE");
    if (!root_file || root_file->IsZombie()) {
        std::cerr << "Error: Could not create or open ROOT file!" << std::endl;
        return;
    }
    std::cout << "ROOT file created/opened successfully" << std::endl;

    // Create histograms for each z range, both for x-y, x-z, and z-y planes
    for (double z_start = z_min; z_start < z_max; z_start += z_step) {
        histograms_xy.push_back(new TH2D(Form("hist_xy_%.1f_%.1f", z_start, z_start + z_step),
                                         Form("x-y Coordinates (z in [%.1f, %.1f]); x; y", z_start, z_start + z_step),
                                         100, -5500, 5500, 100, -5500, 5500));

        histograms_xz.push_back(new TH2D(Form("hist_xz_%.1f_%.1f", z_start, z_start + z_step),
                                         Form("x-z Coordinates (z in [%.1f, %.1f]); x; z", z_start, z_start + z_step),
                                         100, -5500, 5500, 100, -6000, 6000));

        histograms_zy.push_back(new TH2D(Form("hist_zy_%.1f_%.1f", z_start, z_start + z_step),
                                         Form("z-y Coordinates (z in [%.1f, %.1f]); z; y", z_start, z_start + z_step),
                                         100, -6000, 6000, 100, -5500, 5500));
    }

    // Read configuration parameters
    if (module_properties.has_key("calo_details"))
        sd_calo_details = module_properties.fetch_boolean("calo_details");
    else 
        sd_calo_details = false;

    if (module_properties.has_key("tracker_details"))
        sd_tracker_details = module_properties.fetch_boolean("tracker_details");
    else 
        sd_tracker_details = false;

    this->_set_initialized(true);
}

dpp::chain_module::process_status falaise_skeleton_module_sd::process(datatools::things& event)
{
    sd_event_counter += 1;

    // Stop processing after 1 million events
    if (sd_event_counter > max_events) {
        std::cout << "Processed " << max_events << " events. Stopping..." << std::endl;
        return dpp::base_module::PROCESS_SUCCESS; // Returning success to stop further processing
    }

    bool event_passed_already = false;

    // Skip processing if SD bank is not present
    if (!event.has("SD"))
        return dpp::base_module::PROCESS_SUCCESS;

    // Retrieve the SD bank
    const mctools::simulated_data& SD = event.get<mctools::simulated_data>("SD");

    // Check if SD bank has data
    if (SD.has_data())
    {
        // Extract the vertex position and primary event
        double trueVertexX = SD.get_vertex().x();
        double trueVertexY = SD.get_vertex().y();
        double trueVertexZ = SD.get_vertex().z();
        mctools::simulated_data::primary_event_type primaryEvent = SD.get_primary_event();

        // Process tracker step hits if available
        size_t nb_tracker_step_hits = SD.has_step_hits("__visu.tracks") ? SD.get_step_hits("__visu.tracks").size() : 0;
        if (nb_tracker_step_hits > 0)
        {
            for (const auto& a_step_hit : SD.get_step_hits("__visu.tracks"))
            {
                const std::string name = a_step_hit->get_particle_name();
                const geomtools::vector_3d pos = a_step_hit->get_position_stop();

                if (name == "neutron" && !event_passed_already)
                {
                    // Fill histograms based on z value
                    double z = pos.z();

                    // Determine the appropriate z range for the current z value and fill the corresponding histograms
                    for (size_t i = 0; i < histograms_xy.size(); ++i)
                    {
                        double z_start = z_min + i * z_step;
                        double z_end = z_start + z_step;
                        if (z >= z_start && z < z_end)
                        {
                            histograms_xy[i]->Fill(pos.x(), pos.y());
                            histograms_xz[i]->Fill(pos.x(), pos.z());
                            histograms_zy[i]->Fill(pos.z(), pos.y());
                            break;
                        }
                    }

                    // Mark event as processed
                    counter_event_passed += 1;
                    event_passed_already = true;
                }
            }
        }
    }

    std::cout << "Processed " << counter_event_passed << " out of " << sd_event_counter << " events" << std::endl;

    return dpp::base_module::PROCESS_SUCCESS;
}
