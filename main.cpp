#include <igl/opengl/glfw/Viewer.h>
#include <igl/opengl/glfw/imgui/ImGuiMenu.h>
#include <igl/opengl/glfw/imgui/ImGuiHelpers.h>
#include <igl/readOBJ.h>
#include <igl/readOFF.h>
#include <igl/readPLY.h>
#include <imgui.h>
#include "portable-file-dialogs.h"
#include <igl/unproject.h>
#include <igl/unproject_onto_mesh.h>
#include <igl/swept_volume.h>
#include <iostream>
#include <cmath>
#include "manip.h"

enum class AppMode {
    EDIT_DEFORMATION,      // User is editing the base mesh
    NESTED_DOLL_DESIGN     // User is customizing nested dolls
};

// Mesh indices in viewer.data_list
const int MESH_WORKING = 0;      // The mesh being edited/displayed in edit mode
const int MESH_OUTER_SHELL = 1;  // Outer shell in nested doll mode
const int MESH_INNER_SHELL = 2;  // Inner shell in nested doll mode
const int MESH_NESTED = 3;       // Nested doll mesh
const int MESH_PLANE = 4;        // Cutting plane
const int MESH_TOP_HALF = 5;     // Top half of split shell
const int MESH_BOTTOM_HALF = 6;  // Bottom half of split shell
const int MESH_SWEPT_TOP = 7;    // Swept volume top
const int MESH_SWEPT_BOTTOM = 8; // Swept volume bottom

int main(int argc, char *argv[])
{
    // ============ STATE MANAGEMENT ============
    AppMode current_mode = AppMode::EDIT_DEFORMATION;

    // Original mesh (never modified after loading)
    Eigen::MatrixXd V_original;
    Eigen::MatrixXi F_original;

    // Working mesh (used as base for deformation)
    Eigen::MatrixXd V_working;

    // Final deformed mesh (result after applying deformation)
    Eigen::MatrixXd V_deformed;

    // Mesh for nested doll design
    Eigen::MatrixXd V_base;  // Base template for nested mesh
    Eigen::MatrixXi F;       // Faces (shared across all meshes)

    Eigen::MatrixXd V_outer, V_outer_inner_shell;
    Eigen::MatrixXi F_inner_flipped;
    Eigen::MatrixXd nested_mesh;

    std::vector<Eigen::MatrixXd> V_dolls;
    std::vector<Eigen::MatrixXi> F_dolls;

    // ============ SCULPTING STATE ============
    bool is_sculpting = false;
    Eigen::Vector3d last_mouse_pos_3d;
    float brush_radius = 0.1f;
    float brush_strength = 0.5f;

    // ============ UI PARAMETERS ============
    float slider_value = 1.f;
    float shell_thickness = 0.001f;
    int n_nests = 1;
    bool show_mesh_lines = true;  // Toggle for mesh wireframe

    // Inner mesh translation
    float translate_x = 0.0f;
    float translate_y = 0.0f;
    float translate_z = 0.0f;

    // Deformation mode toggle
    int start_from_original = 0;  // 0 = start from last edited, 1 = start from original

    // ============ SWEPT VOLUME PARAMETERS ============
    const int grid_size = 75;
    const int time_steps = 200;
    const double isolevel = 0;

    // ============ CUTTING PLANE PARAMETERS ============
    float cutting_plane_y_coord = 0.5f;
    double plane_size = 2.0;

    // ============ VIEWER SETUP ============
    igl::opengl::glfw::Viewer viewer;
    igl::opengl::glfw::imgui::ImGuiPlugin plugin;
    viewer.plugins.push_back(&plugin);
    igl::opengl::glfw::imgui::ImGuiMenu menu;
    plugin.widgets.push_back(&menu);

    // ============ HELPER FUNCTIONS ============

    auto clear_meshes_from = [&](int start_index) {
        // Delete all meshes from start_index onwards
        while(viewer.data_list.size() > start_index) {
            viewer.erase_mesh(viewer.data_list.size() - 1);
        }
    };

    auto ensure_mesh_exists = [&](int index) {
        // Create meshes up to the desired index if they don't exist
        while(viewer.data_list.size() <= index) {
            viewer.append_mesh();
        }
    };

    auto hide_all_meshes = [&]() {
        for(size_t i = 0; i < viewer.data_list.size(); i++) {
            viewer.data_list[i].is_visible = false;
        }
    };

    // Smooth falloff function (0 at edge, 1 at center)
    auto smooth_falloff = [](double distance, double radius) -> double {
        if(distance >= radius) return 0.0;
        double t = distance / radius;
        // Smooth cubic falloff
        return (1.0 - t * t) * (1.0 - t * t);
    };

    // Clay-like sculpting: move vertices along drag direction with smooth falloff
    auto apply_clay_sculpting = [&](const Eigen::Vector3d& center, const Eigen::Vector3d& displacement) {
        for(int i = 0; i < V_working.rows(); i++) {
            Eigen::Vector3d vertex_pos = V_working.row(i).transpose();
            double distance = (vertex_pos - center).norm();

            if(distance < brush_radius) {
                double weight = smooth_falloff(distance, brush_radius);
                Eigen::Vector3d scaled_displacement = displacement * weight * brush_strength;
                V_working.row(i) += scaled_displacement.transpose();
            }
        }

        // Update visualization
        viewer.data_list[MESH_WORKING].set_vertices(V_working);
        viewer.data_list[MESH_WORKING].compute_normals();
    };

    auto update_nested_mesh = [&]() {
        if(V_base.size() == 0) return;

        nested_mesh = resize_mesh(V_base, slider_value);
        Eigen::RowVector3d translation(translate_x, translate_y, translate_z);
        nested_mesh = nested_mesh.rowwise() + translation;

        ensure_mesh_exists(MESH_NESTED);
        viewer.data_list[MESH_NESTED].set_vertices(nested_mesh);

        bool intersects_outer = meshes_intersect(nested_mesh, F, V_outer, F);
        bool intersects_inner = meshes_intersect(nested_mesh, F, V_outer_inner_shell, F_inner_flipped);

        if(intersects_outer || intersects_inner) {
            viewer.data_list[MESH_NESTED].set_colors(Eigen::RowVector3d(1.0, 0.0, 0.0));
        } else {
            viewer.data_list[MESH_NESTED].set_colors(Eigen::RowVector3d(0.0, 1.0, 0.0));
        }
    };

    auto shell_changed = [&]() {
        if(V_base.size() == 0) return;

        V_outer = V_base;
        V_outer_inner_shell = offset_along_normals(V_outer, F, -shell_thickness);

        F_inner_flipped = F;
        F_inner_flipped.col(1).swap(F_inner_flipped.col(2));

        ensure_mesh_exists(MESH_INNER_SHELL);

        viewer.data_list[MESH_OUTER_SHELL].set_vertices(V_outer);
        viewer.data_list[MESH_OUTER_SHELL].show_faces = false;

        viewer.data_list[MESH_INNER_SHELL].set_mesh(V_outer_inner_shell, F_inner_flipped);
        viewer.data_list[MESH_INNER_SHELL].show_faces = false;
    };

    auto update_plane = [&]() {
        Eigen::RowVector3d p0(0.0, cutting_plane_y_coord, 0.0);
        Eigen::RowVector3d u(1.0, 0.0, 0.0);
        Eigen::RowVector3d v(0.0, 0.0, 1.0);

        Eigen::MatrixXd V_plane;
        Eigen::MatrixXi F_plane;

        V_plane.resize(4,3);
        V_plane.row(0) = p0 + plane_size*u + plane_size*v;
        V_plane.row(1) = p0 - plane_size*u + plane_size*v;
        V_plane.row(2) = p0 - plane_size*u - plane_size*v;
        V_plane.row(3) = p0 + plane_size*u - plane_size*v;

        F_plane.resize(2,3);
        // Flip the winding order to make normals point up
        F_plane << 0,2,1, 0,3,2;  // Changed from: 0,1,2, 0,2,3

        ensure_mesh_exists(MESH_PLANE);
        viewer.data_list[MESH_PLANE].set_mesh(V_plane, F_plane);
        viewer.data_list[MESH_PLANE].set_colors(Eigen::RowVector3d(0.5,0.5,1.0));
        viewer.data_list[MESH_PLANE].show_faces = true;
        viewer.data_list[MESH_PLANE].show_lines = true;
        viewer.data_list[MESH_PLANE].is_visible = true;
    };

    // ============ MODE SETUP FUNCTIONS ============

    auto setup_edit_mode = [&]() {
        current_mode = AppMode::EDIT_DEFORMATION;
        is_sculpting = false;

        // Delete all meshes beyond the working mesh
        clear_meshes_from(MESH_OUTER_SHELL);

        // Ensure working mesh exists
        ensure_mesh_exists(MESH_WORKING);

        // Hide all meshes first
        hide_all_meshes();

        // Determine which mesh to edit
        if(start_from_original == 1) {
            V_working = V_original;
        } else {
            // Start from last edited version (V_deformed if it exists, otherwise original)
            V_working = (V_deformed.size() > 0) ? V_deformed : V_original;
        }

        // Display single mesh for editing
        viewer.data_list[MESH_WORKING].clear();
        viewer.data_list[MESH_WORKING].set_mesh(V_working, F);
        viewer.data_list[MESH_WORKING].show_faces = true;
        viewer.data_list[MESH_WORKING].show_lines = show_mesh_lines;
        viewer.data_list[MESH_WORKING].set_colors(Eigen::RowVector3d(0.9, 0.9, 0.9));
        viewer.data_list[MESH_WORKING].is_visible = true;
    };

    auto apply_deformation = [&]() {
        // Save the current working mesh as the deformed result
        V_deformed = V_working;
        std::cout << "Deformation applied and saved!" << std::endl;
    };

    auto setup_nested_doll_mode = [&]() {
        current_mode = AppMode::NESTED_DOLL_DESIGN;

        // Delete meshes from MESH_PLANE onwards (keep outer, inner, nested shells)
        clear_meshes_from(MESH_PLANE);

        // Use the deformed mesh as base (or original if no deformation)
        V_base = (V_deformed.size() > 0) ? V_deformed : V_original;

        // Reset translation and cutting plane
        translate_x = translate_y = translate_z = 0.0f;
        cutting_plane_y_coord = 0.5f;

        // Ensure we have all needed meshes
        ensure_mesh_exists(MESH_NESTED);

        // Hide all meshes first
        hide_all_meshes();

        // Set up the three main meshes
        viewer.data_list[MESH_OUTER_SHELL].set_mesh(V_base, F);
        viewer.data_list[MESH_OUTER_SHELL].is_visible = true;

        viewer.data_list[MESH_INNER_SHELL].set_mesh(V_base, F);
        viewer.data_list[MESH_INNER_SHELL].is_visible = true;

        viewer.data_list[MESH_NESTED].set_mesh(V_base, F);
        viewer.data_list[MESH_NESTED].is_visible = true;

        // Apply wireframe setting to all visible meshes
        viewer.data_list[MESH_OUTER_SHELL].show_lines = show_mesh_lines;
        viewer.data_list[MESH_INNER_SHELL].show_lines = show_mesh_lines;
        viewer.data_list[MESH_NESTED].show_lines = show_mesh_lines;

        shell_changed();
        update_nested_mesh();
        update_plane();
    };

    auto visualize_shell_split = [&]() {
        if(V_base.size() == 0) return;

        // Delete plane and anything after top/bottom halves
        clear_meshes_from(MESH_TOP_HALF);

        // Hide the plane
        if(viewer.data_list.size() > MESH_PLANE) {
            viewer.data_list[MESH_PLANE].is_visible = false;
        }

        auto create_closed_shell_half = [](
                                            const Eigen::MatrixXd& outer_V, const Eigen::MatrixXi& outer_F,
                                            const Eigen::MatrixXd& inner_V, const Eigen::MatrixXi& inner_F,
                                            Eigen::MatrixXd& shell_V, Eigen::MatrixXi& shell_F) {

            int n_outer = outer_V.rows();
            int n_inner = inner_V.rows();

            shell_V.resize(n_outer + n_inner, 3);
            shell_V.block(0, 0, n_outer, 3) = outer_V;
            shell_V.block(n_outer, 0, n_inner, 3) = inner_V;

            int n_outer_faces = outer_F.rows();
            int n_inner_faces = inner_F.rows();

            shell_F.resize(n_outer_faces + n_inner_faces, 3);
            shell_F.block(0, 0, n_outer_faces, 3) = outer_F;

            for(int i = 0; i < n_inner_faces; i++) {
                shell_F.row(n_outer_faces + i) = inner_F.row(i).array() + n_outer;
            }
        };

        Eigen::MatrixXd outer_top_V, outer_bottom_V;
        Eigen::MatrixXi outer_top_F, outer_bottom_F;
        bool outer_success = split_mesh_open(V_outer, F, outer_top_V, outer_top_F,
                                             outer_bottom_V, outer_bottom_F, cutting_plane_y_coord);

        Eigen::MatrixXd inner_shell_top_V, inner_shell_bottom_V;
        Eigen::MatrixXi inner_shell_top_F, inner_shell_bottom_F;
        bool inner_success = split_mesh_open(V_outer_inner_shell, F,
                                             inner_shell_top_V, inner_shell_top_F,
                                             inner_shell_bottom_V, inner_shell_bottom_F, cutting_plane_y_coord);

        if(!outer_success || !inner_success) {
            std::cerr << "Failed to split shell meshes" << std::endl;
            return;
        }

        inner_shell_top_F.col(1).swap(inner_shell_top_F.col(2));
        inner_shell_bottom_F.col(1).swap(inner_shell_bottom_F.col(2));

        Eigen::MatrixXd top_shell_V, bottom_shell_V;
        Eigen::MatrixXi top_shell_F, bottom_shell_F;

        create_closed_shell_half(outer_top_V, outer_top_F,
                                 inner_shell_top_V, inner_shell_top_F,
                                 top_shell_V, top_shell_F);

        create_closed_shell_half(outer_bottom_V, outer_bottom_F,
                                 inner_shell_bottom_V, inner_shell_bottom_F,
                                 bottom_shell_V, bottom_shell_F);

        Eigen::RowVector3d translationUp(0, 0.15, 0);
        Eigen::RowVector3d translationDown(0, -0.15, 0);

        top_shell_V = top_shell_V.rowwise() + translationUp;
        bottom_shell_V = bottom_shell_V.rowwise() + translationDown;

        // Hide outer and inner shells
        viewer.data_list[MESH_OUTER_SHELL].is_visible = false;
        viewer.data_list[MESH_INNER_SHELL].is_visible = false;

        // Create split shell meshes
        ensure_mesh_exists(MESH_BOTTOM_HALF);

        viewer.data_list[MESH_TOP_HALF].set_mesh(top_shell_V, top_shell_F);
        viewer.data_list[MESH_TOP_HALF].show_faces = true;
        viewer.data_list[MESH_TOP_HALF].show_lines = show_mesh_lines;
        viewer.data_list[MESH_TOP_HALF].set_colors(Eigen::RowVector3d(0.7, 0.7, 0.9));
        viewer.data_list[MESH_TOP_HALF].face_based = false;
        viewer.data_list[MESH_TOP_HALF].is_visible = true;

        viewer.data_list[MESH_BOTTOM_HALF].set_mesh(bottom_shell_V, bottom_shell_F);
        viewer.data_list[MESH_BOTTOM_HALF].show_faces = true;
        viewer.data_list[MESH_BOTTOM_HALF].show_lines = show_mesh_lines;
        viewer.data_list[MESH_BOTTOM_HALF].set_colors(Eigen::RowVector3d(0.7, 0.7, 0.9));
        viewer.data_list[MESH_BOTTOM_HALF].face_based = false;
        viewer.data_list[MESH_BOTTOM_HALF].is_visible = true;

        bool intersects_outer = meshes_intersect(nested_mesh, F, V_outer, F);
        bool intersects_inner = meshes_intersect(nested_mesh, F, V_outer_inner_shell, F_inner_flipped);

        if(intersects_outer || intersects_inner) {
            viewer.data_list[MESH_NESTED].set_colors(Eigen::RowVector3d(1.0, 0.0, 0.0));
        } else {
            viewer.data_list[MESH_NESTED].set_colors(Eigen::RowVector3d(0.0, 1.0, 0.0));
        }

        viewer.data_list[MESH_NESTED].show_lines = show_mesh_lines;
        viewer.data_list[MESH_NESTED].face_based = false;
    };

    auto visualize_swept_volume = [&]() {
        if(V_base.size() == 0) return;

        Eigen::MatrixXd SV_top, SV_bottom;
        Eigen::MatrixXi SF_top, SF_bottom;

        const auto & transform_top = [](const double t)->Eigen::Affine3d {
            Eigen::Affine3d T = Eigen::Affine3d::Identity();
            T.translate(Eigen::Vector3d(-0.5,0,0));
            T.rotate(Eigen::AngleAxisd(t*0.5*igl::PI,Eigen::Vector3d(0,0,1)));
            T.translate(Eigen::Vector3d(0.5,0,0));
            return T;
        };

        const auto & transform_bottom = [](const double t)->Eigen::Affine3d {
            Eigen::Affine3d T = Eigen::Affine3d::Identity();
            T.translate(Eigen::Vector3d(0.5,0,0));
            T.rotate(Eigen::AngleAxisd(t*0.5*igl::PI,Eigen::Vector3d(0,0,1)));
            T.translate(Eigen::Vector3d(-0.5,0,0));
            return T;
        };

        if (viewer.data_list.size() < MESH_BOTTOM_HALF + 1) {
            std::cerr << "Must visualize shell split first!" << std::endl;
            return;
        }

        igl::swept_volume(viewer.data_list[MESH_TOP_HALF].V, viewer.data_list[MESH_TOP_HALF].F,
                          transform_top, time_steps, grid_size, isolevel, SV_top, SF_top);

        igl::swept_volume(viewer.data_list[MESH_BOTTOM_HALF].V, viewer.data_list[MESH_BOTTOM_HALF].F,
                          transform_bottom, time_steps, grid_size, isolevel, SV_bottom, SF_bottom);

        Eigen::RowVector3d translationUp(0, 0.5, 0);
        Eigen::RowVector3d translationDown(0, -0.5, 0);

        SV_top = SV_top.rowwise() + translationUp;
        SV_bottom = SV_bottom.rowwise() + translationDown;

        ensure_mesh_exists(MESH_SWEPT_BOTTOM);

        viewer.data_list[MESH_SWEPT_TOP].set_mesh(SV_top, SF_top);
        viewer.data_list[MESH_SWEPT_TOP].show_faces = true;
        viewer.data_list[MESH_SWEPT_TOP].show_lines = show_mesh_lines;
        viewer.data_list[MESH_SWEPT_TOP].set_colors(Eigen::RowVector3d(0.5, 0.8, 0.8));
        viewer.data_list[MESH_SWEPT_TOP].is_visible = true;

        viewer.data_list[MESH_SWEPT_BOTTOM].set_mesh(SV_bottom, SF_bottom);
        viewer.data_list[MESH_SWEPT_BOTTOM].show_faces = true;
        viewer.data_list[MESH_SWEPT_BOTTOM].show_lines = show_mesh_lines;
        viewer.data_list[MESH_SWEPT_BOTTOM].set_colors(Eigen::RowVector3d(0.5, 0.8, 0.8));
        viewer.data_list[MESH_SWEPT_BOTTOM].is_visible = true;
    };

    auto load_mesh = [&](const std::string& filename) {
        bool success = false;

        if (filename.find(".obj") != std::string::npos) {
            success = igl::readOBJ(filename, V_original, F_original);
        } else if (filename.find(".off") != std::string::npos) {
            success = igl::readOFF(filename, V_original, F_original);
        } else if (filename.find(".ply") != std::string::npos) {
            success = igl::readPLY(filename, V_original, F_original);
        }

        if (success) {
            F = F_original;
            V_working = V_original;
            V_deformed.resize(0, 0);  // Clear any previous deformation

            auto min_point = V_original.colwise().minCoeff();
            auto max_point = V_original.colwise().maxCoeff();
            auto bbox_size = (max_point - min_point).norm();
            brush_radius = bbox_size * 0.1f;  // 10% of bbox size

            setup_edit_mode();
        } else {
            std::cerr << "Failed to load: " << filename << std::endl;
        }

        return success;
    };

    // ============ UI CALLBACKS ============

    std::function<void()> ui_edit_mode, ui_nested_doll_mode;

    ui_edit_mode = [&]() {
        ImGui::PushStyleColor(ImGuiCol_Text, ImVec4(1.0f, 0.8f, 0.2f, 1.0f));
        ImGui::Text("=== CLAY SCULPTING MODE ===");
        ImGui::PopStyleColor();
        ImGui::Spacing();

        // Wireframe toggle
        if (ImGui::Checkbox("Show Wireframe", &show_mesh_lines)) {
            if(viewer.data_list.size() > MESH_WORKING) {
                viewer.data_list[MESH_WORKING].show_lines = show_mesh_lines;
            }
        }
        ImGui::Spacing();
        ImGui::Separator();
        ImGui::Spacing();

        if (ImGui::Button("Load mesh...", ImVec2(-1, 0))) {
            auto selection = pfd::open_file("Select a mesh file", ".",
                                            { "Mesh Files", "*.obj *.off *.ply",
                                             "All Files", "*" }).result();
            if (!selection.empty()) {
                load_mesh(selection[0]);
            }
        }

        ImGui::Spacing();
        ImGui::Separator();
        ImGui::Spacing();

        ImGui::Text("Deformation Source:");
        ImGui::RadioButton("Start from last edited version", &start_from_original, 0);
        ImGui::RadioButton("Start from original mesh", &start_from_original, 1);

        if (ImGui::Button("Reset to selected version", ImVec2(-1, 0))) {
            setup_edit_mode();
        }

        ImGui::Spacing();
        ImGui::Separator();
        ImGui::Spacing();

        ImGui::Text("Brush Settings:");
        if (ImGui::SliderFloat("Brush Radius", &brush_radius, 0.01f, 0.5f)) {
            // Radius updated
        }

        if (ImGui::SliderFloat("Brush Strength", &brush_strength, 0.1f, 2.0f)) {
            // Strength updated
        }

        ImGui::Spacing();
        ImGui::Separator();
        ImGui::Spacing();

        ImGui::TextWrapped("Clay Sculpting Instructions:");
        ImGui::BulletText("Click and drag to sculpt like clay");
        ImGui::BulletText("Smooth falloff from brush center");
        ImGui::BulletText("Real-time interactive deformation");
        ImGui::BulletText("Adjust radius for larger/smaller brush");
        ImGui::BulletText("Adjust strength for subtle/strong effect");

        ImGui::Spacing();
        ImGui::Separator();
        ImGui::Spacing();

        if (ImGui::Button("Apply Deformation & Continue", ImVec2(-1, 0))) {
            apply_deformation();
            setup_nested_doll_mode();
            menu.callback_draw_viewer_menu = ui_nested_doll_mode;
        }
    };

    ui_nested_doll_mode = [&]() {
        ImGui::PushStyleColor(ImGuiCol_Text, ImVec4(0.2f, 0.8f, 1.0f, 1.0f));
        ImGui::Text("=== NESTED DOLL DESIGN MODE ===");
        ImGui::PopStyleColor();
        ImGui::Spacing();

        // Wireframe toggle
        if (ImGui::Checkbox("Show Wireframe", &show_mesh_lines)) {
            // Apply to all visible meshes
            for(size_t i = 0; i < viewer.data_list.size(); i++) {
                if(viewer.data_list[i].is_visible) {
                    viewer.data_list[i].show_lines = show_mesh_lines;
                }
            }
        }
        ImGui::Spacing();
        ImGui::Separator();
        ImGui::Spacing();

        if (ImGui::Button("Return to Edit Deformation", ImVec2(-1, 0))) {
            start_from_original = 0;  // Set to "Start from last edited version"
            setup_edit_mode();
            menu.callback_draw_viewer_menu = ui_edit_mode;
            return;
        }

        ImGui::Spacing();

        if (ImGui::Button("Reset to Original Mesh", ImVec2(-1, 0))) {
            // Clear the deformed mesh - revert to original
            V_deformed.resize(0, 0);
            V_working = V_original;
            translate_x = translate_y = translate_z = 0.0f;
            slider_value = 1.0f;
            shell_thickness = 0.001f;
            cutting_plane_y_coord = 0.5f;

            // Set to start from original and go to edit mode
            start_from_original = 1;
            setup_edit_mode();
            menu.callback_draw_viewer_menu = ui_edit_mode;

            std::cout << "Reset to original mesh - all changes discarded" << std::endl;
            return;
        }

        ImGui::Spacing();
        ImGui::Separator();
        ImGui::Spacing();

        if (ImGui::SliderFloat("Nested Scale", &slider_value, 0.0f, 1.0f)) {
            update_nested_mesh();
        }

        if (ImGui::SliderFloat("Shell Thickness", &shell_thickness, 0.001f, 0.1f)) {
            shell_changed();
        }

        if(ImGui::SliderInt("Number of Nests", &n_nests, 1, 10)) {
            // Future implementation
        }

        if(ImGui::SliderFloat("Cutting Plane Y", &cutting_plane_y_coord, -1, 1)) {
            update_plane();
        }

        ImGui::Spacing();
        ImGui::Separator();
        ImGui::Spacing();

        ImGui::Text("Translate Inner Mesh");

        bool translation_changed = false;
        if (ImGui::SliderFloat("Translate X", &translate_x, -1.0f, 1.0f)) {
            translation_changed = true;
        }
        if (ImGui::SliderFloat("Translate Y", &translate_y, -1.0f, 1.0f)) {
            translation_changed = true;
        }
        if (ImGui::SliderFloat("Translate Z", &translate_z, -1.0f, 1.0f)) {
            translation_changed = true;
        }

        if (translation_changed) {
            update_nested_mesh();
        }

        if (ImGui::Button("Reset Translation", ImVec2(-1, 0))) {
            translate_x = translate_y = translate_z = 0.0f;
            update_nested_mesh();
        }

        ImGui::Spacing();
        ImGui::Separator();
        ImGui::Spacing();

        if (ImGui::Button("Visualize Shell Split", ImVec2(-1, 0))) {
            if(V_base.size() == 0) return;
            visualize_shell_split();
        }

        if (ImGui::Button("Visualize Swept Volume", ImVec2(-1, 0))) {
            if(V_base.size() == 0) return;
            visualize_swept_volume();
        }

        if (ImGui::Button("Generate dolls...", ImVec2(-1, 0))) {
            if(V_base.size() == 0) return;
            std::cout << "Generate dolls - Coming soon!" << std::endl;
        }
    };

    // ============ MOUSE CALLBACKS FOR CLAY SCULPTING ============

    viewer.callback_mouse_down = [&](igl::opengl::glfw::Viewer& viewer, int, int) -> bool {
        // Only allow sculpting in EDIT mode
        if(current_mode != AppMode::EDIT_DEFORMATION) return false;

        Eigen::Vector3f bc_hit;
        int fid;
        auto x = viewer.current_mouse_x;
        auto y = viewer.core().viewport(3) - static_cast<float>(viewer.current_mouse_y);

        if (igl::unproject_onto_mesh(Eigen::Vector2f(x, y),
                                     viewer.core().view,
                                     viewer.core().proj,
                                     viewer.core().viewport,
                                     V_working,
                                     F,
                                     fid,
                                     bc_hit)) {
            // Compute the actual 3D hit position on the mesh
            Eigen::RowVector3d hit_pos =
                V_working.row(F(fid, 0)) * bc_hit(0) +
                V_working.row(F(fid, 1)) * bc_hit(1) +
                V_working.row(F(fid, 2)) * bc_hit(2);

            last_mouse_pos_3d = hit_pos.transpose();
            is_sculpting = true;
            return true;
        }
        return false;
    };

    viewer.callback_mouse_move = [&](igl::opengl::glfw::Viewer& viewer, int, int) -> bool {
        if(current_mode != AppMode::EDIT_DEFORMATION || !is_sculpting) return false;

        // Find the closest point on the mesh to the current mouse ray
        Eigen::Vector3f bc_hit;
        int fid;
        auto x = viewer.current_mouse_x;
        auto y = viewer.core().viewport(3) - static_cast<float>(viewer.current_mouse_y);

        if (igl::unproject_onto_mesh(Eigen::Vector2f(x, y),
                                     viewer.core().view,
                                     viewer.core().proj,
                                     viewer.core().viewport,
                                     V_working,
                                     F,
                                     fid,
                                     bc_hit)) {
            // Compute the actual 3D hit position on the mesh
            Eigen::RowVector3d current_pos =
                V_working.row(F(fid, 0)) * bc_hit(0) +
                V_working.row(F(fid, 1)) * bc_hit(1) +
                V_working.row(F(fid, 2)) * bc_hit(2);

            // Compute displacement since last frame
            Eigen::Vector3d displacement = current_pos.transpose() - last_mouse_pos_3d;

            // Apply clay sculpting with smooth falloff
            apply_clay_sculpting(current_pos.transpose(), displacement);

            // Update last position
            last_mouse_pos_3d = current_pos.transpose();
        }

        return true;
    };

    viewer.callback_mouse_up = [&](igl::opengl::glfw::Viewer& viewer, int, int) -> bool {
        if(current_mode != AppMode::EDIT_DEFORMATION) return false;

        if (is_sculpting) {
            is_sculpting = false;
            std::cout << "Sculpting stroke complete" << std::endl;
            return true;
        }

        return false;
    };

    // ============ INITIALIZATION ============

    menu.callback_draw_viewer_menu = ui_edit_mode;
    viewer.launch();

    return 0;
}
