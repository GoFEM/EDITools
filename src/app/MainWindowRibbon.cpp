#include "app/MainWindow.h"
#include "ui_MainWindow.h"
#include "ui/masking/AutoMaskWorkflow.h"
#include "ui/workspace/CommandIcons.h"
#include "ui/workspace/TFViewControls.h"
#include "ui/workspace/WorkspaceView.h"

void MainWindow::setupRibbon()
{
  const auto command = [this](const char *name, const QString &label, const char *glyph = nullptr, bool needsSurvey = false) {
    auto *action = findChild<QAction *>(QLatin1String(name));
    Q_ASSERT(action);
    action->setIconText(label);
    if(glyph) action->setIcon(commandIcon(glyph, true));
    if(needsSurvey) surveyActions.push_back(action);
    return action;
  };
  auto *open = command("actionLoad_project", tr("Open"), "folder-open");
  auto *save = command("actionSave_project", tr("Save"), "save", true);
  auto *undo = command("actionUndo", tr("Undo"), "arrow-undo");
  auto *redo = command("actionRedo", tr("Redo"), "arrow-redo");
  viewControls = new TFViewControls(this, [this](int i) { return viewRange(i); },
    [this](int i, TFViewRange range) { setViewRange(i, range); }, [this] { applyViewStyle(); });
  auto *fit = ui->menuPlot->addAction(tr("Fit all TF axes"));
  fit->setObjectName("actionFit_TF_axes"); fit->setIcon(commandIcon("arrow-expand"));
  connect(fit, &QAction::triggered, this, [this] {
    for(int i = 0; i < 5; ++i) { auto range = viewRange(i); range.automatic = true; setViewRange(i, range); }
  });
  auto *reset = ui->menuPlot->addAction(tr("Reset TF appearance"));
  reset->setObjectName("actionReset_TF_appearance"); reset->setIcon(commandIcon("arrow-undo"));
  connect(reset, &QAction::triggered, this, [this] { viewControls->setStyle({}); applyViewStyle(); });
  const auto action = [this](const char *name) { return findChild<QAction *>(name); };
  using Layout = CommandRibbon::Layout;
  auto *link = command("actionLink_tensor_masks", tr("Link Z / PT"), "link");
  auto *mask = command("actionActivate_masking_mode", tr("Masking mode"), "edit");
  auto *newTab = command("actionNew_view", tr("New tab"), "tab-new", true);
  auto *profile = command("actionProfile_analysis", tr("2D profile"), "profile", true);
  auto *periodMap = command("actionPeriod_maps", tr("PT / induction"), "map", true);
  auto *guides = command("actionShow_rho_plus", tr("Rho+ guides"), "data-line");
  const std::vector<CommandRibbon::Page> workspacePages{
    {tr("&Project"), {
      {tr("Project files"), {open, save}},
      {tr("Import"), {command("actionLoad_EDI", tr("EDI stations"), "document-arrow-down"),
                      command("actionLoad_responses", tr("Responses"), "data-line")}},
      {tr("Workspace"), {newTab, command("actionStation_navigator", tr("Station panel"), "navigator")}},
      {tr("Manage tabs"), {command("actionRename_view", tr("Rename"), "edit"),
                           command("actionDuplicate_view", tr("Duplicate"), "duplicate"),
                           command("actionClose_view", tr("Close tab"), "close"),
                           command("actionReopen_view", tr("Reopen"), "history")}, nullptr, Layout::Compact}
    }, "Project"},
    {tr("&Edit"), {
      {tr("Mask data"), {mask, command("actionGroup_masking", tr("Group masking"), "select-all-on", true), link}},
      {tr("Periods"), {command("actionPeriod_layout", tr("Resample"), "table", true),
                       command("actionDecimate", tr("Decimate"), "filter", true)}},
      {tr("Uncertainty"), {command("actionSet_error_floor", tr("Error floors"), "options", true)}},
      {tr("History"), {undo, redo, command("actionSurvey_history", tr("Edit history"), "history")}}
    }, "Edit"},
    {tr("&Analysis"), {
      {tr("Spatial analysis"), {periodMap, profile}},
      {tr("Compare stations"), {command("actionCompare_stations", tr("Neighbours"), "people-community", true),
                                command("actionSurvey_averages", tr("Survey averages"), "math-symbols", true)}},
      {tr("Quality checks"), {command("actionImpedance_validity", tr("Rho+ validity"), "data-line", true),
                              command("actionCausality", tr("Causality"), "causality", true),
                              command("actionPolarity_review", tr("Polarity"), "arrow-swap", true)}},
      {tr("Responses"), {command("actionFit_statistics", tr("Fit statistics / RMS"), "data-histogram", true)}}
    }, "Analysis"},
    {tr("&Map"), {
      {tr("Survey map"), {command("actionMap_layers", tr("Map layers"), "layer"),
                          command("actionTopography", tr("Topography"), "mountain-location-top", true),
                          command("actionShow_station_names", tr("Station names"), "text-field")}},
      {tr("Markers"), {command("actionStation_markers", tr("Station markers"), "markers"),
                       command("actionSelect_same_marker", tr("Select same marker"), "select-all-on")}},
      {tr("Coordinates"), {command("actionGeographic_coordinates", tr("Latitude / longitude"), "globe", true),
                           command("actionConvert_UTM", tr("UTM / origin"), "my-location", true)}},
      {tr("Open analysis"), {periodMap, profile}}
    }, "Map"},
    {tr("E&xport"), {
      {tr("Active view"), {command("actionView_png", tr("Image PNG"), "image", true),
                           command("actionView_pdf", tr("View PDF"), "document-pdf"),
                           command("actionView_csv", tr("Table CSV"), "table")}},
      {tr("Report"), {command("actionExport_survey_report", tr("Survey PDF"), "document-pdf", true)}},
      {tr("Inversion data"), {command("actionExport_native_MT", tr("Native MT"), "document-arrow-up", true),
                              command("actionExport_in_GoFEM", tr("GoFEM"), "document-arrow-up", true)}}
    }, "Export"}
  };
  auto viewGroups = viewControls->groups();
  fit->setIconText(tr("Fit axes"));
  reset->setIconText(tr("Reset style"));
  viewGroups.push_back({tr("Display"), {command("actionShow_error_bars", tr("Error bars"), "ruler"),
    command("actionPhase_wrap", tr("Wrap phase"), "arrow-repeat-all"), guides, fit, reset}, nullptr, Layout::Compact});
  tfTools = {
    {tr("TF appearance"), viewGroups, "TF appearance"},
    {tr("Auto &mask"), {
      {tr("Review"), {command("actionAuto_mask_preview", tr("Preview"), "eye"),
                     command("actionAuto_masking", tr("Detailed review"), "table"),
                     command("actionAuto_mask_settings", tr("Settings"), "settings")}},
      {tr("Current station"), {command("actionAuto_mask_previous", tr("Previous"), "chevron-left"),
                              command("actionAuto_mask_next", tr("Next"), "chevron-right"),
                              command("actionAuto_mask_apply", tr("Apply"), "checkmark"),
                              command("actionAuto_mask_apply_next", tr("Apply + next"), "checkmark-circle")}, nullptr, Layout::Compact},
      {tr("Selection"), {command("actionAuto_mask_selected", tr("Apply to selected"), "select-all-on")}},
      {tr("Mask links"), {command("actionAuto_mask_pair", tr("Pair diagonals"), "link"), link}, nullptr, Layout::Compact},
      {tr("Checks"), {command("actionAuto_mask_check0", tr("Rho+")), command("actionAuto_mask_check1", tr("Period outliers")),
                      command("actionAuto_mask_check2", tr("Neighbours")), command("actionAuto_mask_check3", tr("Uncertainty")),
                      command("actionAuto_mask_check4", tr("Noisy band"))}, nullptr, Layout::Compact},
      {tr("Components"), {action("actionAuto_mask_XY"), action("actionAuto_mask_YX"),
                          action("actionAuto_mask_Tzx"), action("actionAuto_mask_Tzy")}, nullptr, Layout::Compact}
    }, "Auto mask"}
  };
  for(const auto &page: autoMaskWorkflow->settingsView()->toolPages()) tfTools.push_back(page);
  ui->actionAbout_EDI_Tools->setIcon(commandIcon("info"));
  ribbon = new CommandRibbon(*this, {open, save, undo, redo}, workspacePages, ui->actionAbout_EDI_Tools);
  updateActionAvailability();
}
