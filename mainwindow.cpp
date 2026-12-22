/******************************************************************************
**
**  Copyright 2016 Dale Eason
**  This file is part of DFTFringe
**  is free software: you can redistribute it and/or modify
** it under the terms of the GNU General Public License as published by
** the Free Software Foundation, version 3 of the License

** DFTFringe is distributed in the hope that it will be useful,
** but WITHOUT ANY WARRANTY; without even the implied warranty of
** MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
** GNU General Public License for more details.
**
** You should have received a copy of the GNU General Public License
** along with DFTFringe.  If not, see <http://www.gnu.org/licenses/>.

****************************************************************************/
#include "mainwindow.h"
#include "ui_mainwindow.h"
#include "spdlog/spdlog.h"
#include <QtWidgets>
#include <iostream>
#include <fstream>
#include <sstream>
#include <limits>
#include <cmath>
#include "zernikedlg.h"
#include <QDateTime>
#include <QtCore>
#include <qtconcurrentrun.h>
#include "escapecancel.h"
#include <qtconcurrentrun.h>
#include "zernikes.h"
#include "zernikeprocess.h"
#include "simigramdlg.h"
#include "usercolormapdlg.h"
#include <qlayout.h>
#include <opencv2/opencv.hpp>
#include "simulationsview.h"
#include "outlinehelpdocwidget.h"
#include "bathastigdlg.h"
#include "settingsigram.h"
#include "Circleoutline.h"
#include "cameracalibwizard.h"
#include "astigstatsdlg.h"
#include "astigscatterplot.h"
#include "rmsplot.h"
#include "regionedittools.h"
#include "utils.h"
#include "colorchannel.h"
#include "jitteroutlinedlg.h"
#include "opencv2/opencv.hpp"
#include "rawimage.h"
#include <QUrl>

#include <QNetworkAccessManager>
#include <QNetworkReply>

#include "zapm_interface.h"
#include "zernikeprocess.h"
#include "liveimageview.h"
#include "liveviewdialog.h"
#include <QCollator>
#include <QElapsedTimer>
#include <QRegularExpression>

using namespace QtConcurrent;


std::vector<wavefront*> g_wavefronts;
int g_currentsurface = 0;
QScrollArea *gscrollArea;
MainWindow *MainWindow::me = 0;

MainWindow::MainWindow(QWidget *parent) :
    QMainWindow(parent),
    ui(new Ui::MainWindow), m_jitterOutlineDlg(nullptr), m_showChannels(false), m_showIntensity(false), m_inBatch(false),
    m_skipItem(false), m_OutlineDoneInBatch(false), m_batchMakeSurfaceReady(false), m_astigStatsDlg(0), m_cameraCalibWizard(nullptr)
{
    ui->setupUi(this);
    ui->useAnnulust->hide();
    QList<QAction *> acts = ui->menuBar->actions();
    foreach(QAction* a, acts){
        a->menu()->setToolTipsVisible(true);
    }
    spdlog::get("logger")->info("DFTFringe {} started", APP_VERSION);
    //const QString toolButtonStyle("QToolButton {"
    //                                "border-style: outset;"
    //                                "border-width: 3px;"
    //                                "border-radius:7px;"
    //                                "border-color: darkgray;"
    //                                "font: bold 12px;"
    //                                "min-width: 10em;"
    //                                "padding: 6px;}"
    //                            "QToolButton:hover {background-color: lightblue;"
    //                                    " }");
    //QWidget *rw = ui->toolBar->widgetForAction(ui->actionRead_WaveFront);
    //igramArea = new IgramArea(ui->tabWidget->widget(0));

    //rw = ui->toolBar->widgetForAction(ui->actionSubtract_wave_front);
    //rw->setStyleSheet(toolButtonStyle);
    me = this;
    this->setAttribute(Qt::WA_DeleteOnClose);
    ui->toolBar->setStyleSheet("QToolBar { spacing: 10px;}");

    // Text-only buttons fill the full toolbar height (same as the 40px icon buttons)
    // instead of a thin strip in the middle of the row.
    QWidget *iconBtn = ui->toolBar->widgetForAction(ui->actionLoad_Interferogram);
    int toolBtnHeight = (iconBtn) ? iconBtn->sizeHint().height() : 48;
    const QString textToolButtonStyle("QToolButton {"
                                        "border-style: outset;"
                                        "border-width: 2px;"
                                        "border-radius: 6px;"
                                        "border-color: darkgray;"
                                        "font: bold 12px;"
                                        "padding: 4px 12px;}"
                                    "QToolButton:hover {background-color: lightblue;}"
                                    "QToolButton:pressed {border-style: inset;}");
    QList<QAction *> textActions = {ui->actionRead_WaveFront, ui->actionSave_Zernike_file,
                                    ui->actionSubtract_wave_front, ui->actionAbracadabra};
    foreach (QAction *a, textActions){
        QWidget *w = ui->toolBar->widgetForAction(a);
        if (!w)
            continue;
        w->setStyleSheet(textToolButtonStyle);
        w->setMinimumHeight(toolBtnHeight);
        w->setSizePolicy(QSizePolicy::Preferred, QSizePolicy::Expanding);
    }

    // Green result of Abracadabra, right of its button (hidden until the button has run OK)
    {
        QLabel *ok = new QLabel(ui->toolBar);
        ok->setObjectName("abracadabraOk");
        ok->setStyleSheet("QLabel { color: #1e8a3c; font: bold 14px; padding: 0 6px; }");
        // an expanding spacer pushes the OK and the button to the right edge of the window
        QWidget *spacer = new QWidget(ui->toolBar);
        spacer->setSizePolicy(QSizePolicy::Expanding, QSizePolicy::Preferred);
        ui->toolBar->insertWidget(ui->actionAbracadabra, spacer);
        QAction *okAct = ui->toolBar->insertWidget(ui->actionAbracadabra, ok);   // left of the button, which is the last one
        okAct->setObjectName("abracadabraOkAction");
        okAct->setVisible(false);   // stays until a new interferogram is loaded (hideAbracadabraOk)

        // Directions: today's folder becomes the next direction of a record (187-0, 187-45 ...)
        QCheckBox *dirs = new QCheckBox("Directions", ui->toolBar);
        dirs->setObjectName("abracadabraDirections");
        dirs->setToolTip("Abracadabra takes today's folder as the next direction of a record taken in\n"
                         "several directions: 187-0, 187-45, 187-90 ... (4 or 8 directions, 45 deg apart).\n"
                         "The first may be any angle: rename the folder by hand (187-90) and the next ones go on\n"
                         "from it past 360 (187-135 ... 187-315, 187-0, 187-45).\n"
                         "Direction folders taken and renamed but not processed yet (no <angle>.wft) are found\n"
                         "and, after a question, processed one by one; a new date folder next to them comes last.\n"
                         "A direction taken while Abracadabra works is processed next; a new date folder after a question.\n"
                         "Each direction is saved in its own folder as <angle>.wft.  After the last one the\n"
                         "stand is removed and the record is saved as 0187.wft / .zrn / .jpg as usual.");
        dirs->setStyleSheet("QCheckBox { font: bold 12px; padding: 0 6px; }");
        dirs->setChecked(QSettings().value("abracadabra directions", false).toBool());
        connect(dirs, &QCheckBox::toggled, this, [](bool on){
            QSettings().setValue("abracadabra directions", on);
        });
        // progress of Abracadabra, left of Directions: "Direction 187-45  12 / 40" (shown only while it runs)
        QLabel *prog = new QLabel(ui->toolBar);
        prog->setObjectName("abracadabraProgress");
        prog->setStyleSheet("QLabel { color: #1f5fa8; font: bold 13px; padding: 0 6px; }");
        QAction *progAct = ui->toolBar->insertWidget(ui->actionAbracadabra, prog);   // then Directions, then the button
        progAct->setObjectName("abracadabraProgressAction");
        progAct->setVisible(false);
        ui->toolBar->insertWidget(ui->actionAbracadabra, dirs);
    }

    // Escape stops a long process after its current step (EscapeCancel)
    connect(EscapeCancel::instance(), &EscapeCancel::escapePressed, this, [this](){
        statusBar()->showMessage("Escape: stopping after the current step ...");
    });

    ui->SelectOutSideOutline->setChecked(true);
    setCentralWidget(ui->tabWidget);

    m_colorChannels = new ColorChannelDisplay(nullptr);

    m_intensityPlot = new igramIntensity(nullptr);

    ui->tabWidget->removeTab(0);
    ui->tabWidget->removeTab(0);

    // setup igram window

    scrollArea = new QScrollArea();

    gscrollArea = scrollArea;
    m_igramArea = new IgramArea(scrollArea, this);
    connect(m_igramArea, &IgramArea::imageSize, this, &MainWindow::imageSize);
    connect(m_igramArea, &IgramArea::statusBarUpdate, this, &MainWindow::showMessage);
    connect(zernikeProcess::get_Instance(), &zernikeProcess::statusBarUpdate, this,&MainWindow::showMessage);
    connect(m_igramArea, &IgramArea::upateColorChannels, this, &MainWindow::updateChannels);
    connect(m_igramArea, &IgramArea::showTab,  ui->tabWidget, &QTabWidget::setCurrentIndex);
    connect(this, &MainWindow::gammaChanged, m_igramArea, &IgramArea::gammaChanged);
    m_igramArea->setBackgroundRole(QPalette::Base);
    installEventFilter(m_igramArea);
    //scrollArea->setBackgroundRole(QPalette::Dark);
    scrollArea->setWidget(m_igramArea);
    ui->tabWidget->addTab(scrollArea, "igram");

    m_dftTools = new DFTTools(this);
    m_vortexDebugTool = new vortexDebug(this);

    // setup DFT window
    scrollAreaDft = new QScrollArea;
    scrollAreaDft->setBackgroundRole(QPalette::Base);
    m_dftArea = DFTArea::get_Instance(scrollAreaDft, m_igramArea, m_dftTools, m_vortexDebugTool);
    connect(m_dftArea, &DFTArea::statusBarUpdate, this, &MainWindow::showMessage);
    connect(ui->pushButton, &QAbstractButton::clicked, m_dftArea, &DFTArea::outlineDoneSig);
    scrollAreaDft->setWidget(m_dftArea);
    scrollAreaDft->resize(800,800);
    ui->tabWidget->addTab(scrollAreaDft, "Analyze");

    m_contourTools = new ContourTools(this);
    m_outlineHelp = new outlineHelpDocWidget(this);
    m_jitterOutlineDlg = new jitterOutlineDlg(this);
    connect(m_jitterOutlineDlg, &jitterOutlineDlg::startRequested, this, &MainWindow::startJitter);
    connect(m_jitterOutlineDlg, &jitterOutlineDlg::stopRequested, this, &MainWindow::stopJitter);
    connect(m_jitterOutlineDlg, &QDialog::finished, this, &MainWindow::stopJitter);
    m_outlinePlots = new outlinePlots(this);
    m_surfTools = surfaceAnalysisTools::get_Instance(this);
    m_regionsEdit = new regionEditTools(this);
    m_regionsEdit->hide();
    m_igramArea->m_regionEdit = m_regionsEdit;
    connect(m_regionsEdit, &regionEditTools::addregion,m_igramArea, &IgramArea::addregion);
    connect(m_regionsEdit, &regionEditTools::deleteregion, m_igramArea, &IgramArea::deleteregion);
    connect(m_regionsEdit, &regionEditTools::selectRegion, m_igramArea, &IgramArea::selectRegion);
    //DocWindows
    createDockWindows();

    userMapDlg = new userColorMapDlg();

    m_contourView = new contourView(this, m_contourTools);
    connect(m_contourView, &contourView::zoomMe,this, &MainWindow::zoomContour);
    m_ogl = new OGLView(0, m_contourTools);
    connect(m_ogl, &OGLView::fullScreen, this, &MainWindow::zoomOgl);

    connect(userMapDlg, &userColorMapDlg::colorMapChanged, m_contourView->getPlot(), &ContourPlot::ContourMapColorChanged);
    review = new reviewWindow(this);
    review->s1->addWidget(m_ogl);

    m_profilePlot =  new ProfilePlot(review->s2,m_contourTools);
    connect(m_profilePlot, &ProfilePlot::zoomMe, this, &MainWindow::zoomProfile);
    connect(m_profilePlot, &ProfilePlot::profileAngleChanged, m_contourView->getPlot(), &ContourPlot::drawProfileLine);
    connect(m_contourView->getPlot()    , &ContourPlot::sigPointSelected, m_profilePlot, &ProfilePlot::contourPointSelected);
    m_mirrorDlg = mirrorDlg::get_Instance();
    review->s2->addWidget(review->s1);
    review->s2->addWidget(m_profilePlot);
    m_profilePlot->setStyleSheet( {"border: 3px outset darkgrey;"});
    review->s1->addWidget(m_contourView);
    QRect rec = QGuiApplication::primaryScreen()->geometry();
    review->s1->setSizes({INT_MAX, INT_MAX}); // because these numbers are identical it will default split the 3d view and contour view 50/50
    review->s2->setSizes({ rec.height()/2,  rec.height()/2});
    review->s2->setStyleSheet(
        "QSplitter::handle:vertical{ border: 3px outset #004545; background: #ccffff }"
    );
    review->s1->setStyleSheet(
          "QSplitter::handle:horizontal{ border: 3px outset #004545; background: #ccffff }"
    );

    // make docking border separators larger and teal so they are more obvious to users
    setStyleSheet(
        "QMainWindow::separator { width: 4px; border: 3px outset #004545; background: #ccffff }");

    //Surface Manager
    m_surfaceManager = SurfaceManager::get_instance(this,m_surfTools, m_profilePlot, m_contourView,
                                          m_ogl->m_surface, metrics);
    connect(m_contourView, &contourView::showAllContours, m_surfaceManager, &SurfaceManager::showAllContours);
    connect(m_dftArea, &DFTArea::newWavefront, m_surfaceManager, &SurfaceManager::createWaveFrontFromPhaseMap);
    connect(m_dftArea, &DFTArea::newWavefront, this, [this](){
        m_surfaceManager->setCurrentSourceFolder(QFileInfo(m_igramArea->m_filename).absolutePath());
    });
    connect(m_surfaceManager, &SurfaceManager::diameterChanged,this,&MainWindow::diameterChanged);
    connect(m_surfaceManager, &SurfaceManager::showTab, ui->tabWidget, &QTabWidget::setCurrentIndex);
    connect(m_surfTools, &surfaceAnalysisTools::updateSelected, m_surfaceManager, &SurfaceManager::backGroundUpdate);
    ui->tabWidget->addTab(review, "Results");

    ui->tabWidget->addTab(SimulationsView::getInstance(ui->tabWidget), "Star Test, PSF, MTF");
    ui->tabWidget->addTab(foucaultView::get_Instance(m_surfaceManager), "Ronchi & Foucault");
    scrollArea->setWidgetResizable(true);
    scrollAreaDft->setWidgetResizable(true);
    createActions();

    //Recent Files list
    separatorAct = ui->menuFiles->addSeparator();
    for (int i = 0; i < MaxRecentFiles; ++i)
        ui->menuFiles->addAction(recentFileActs[i]);
    updateRecentFileActions();
    qRegisterMetaType<QVector<int> >();

    connect( m_igramArea, &IgramArea::enableShiftButtons, this,&MainWindow::enableShiftButtons);
    connect(m_dftArea, &DFTArea::dftReady, m_igramArea,&IgramArea::dftReady);
    connect(m_igramArea, &IgramArea::dftCenterFilter, m_dftArea, &DFTArea::dftCenterFilter);
    connect(m_igramArea, &IgramArea::doDFT, m_dftArea, &DFTArea::doDFT);
    enableShiftButtons(true);

    QShortcut *shortcut = new QShortcut(QKeySequence(Qt::Key_I), this);
    QObject::connect(shortcut, &QShortcut::activated, this, &MainWindow::importIgram);

    shortcut = new QShortcut(QKeySequence(Qt::Key_U), this);
    QObject::connect(shortcut, &QShortcut::activated, this, &MainWindow::load_from_url);

    // Create the dialog once as a top-level, non-modal window
    m_helpOverlay = new QDialog(nullptr);
    m_helpOverlay->setWindowTitle("Hot key Help");
    m_helpOverlay->setWindowFlags(Qt::Window | Qt::WindowStaysOnTopHint); // Stays above 3D views, has native minimize/close/drag

    QVBoxLayout *dialogLayout = new QVBoxLayout(m_helpOverlay);
    dialogLayout->setContentsMargins(16, 16, 16, 16);

    QLabel *helpTextLbl = new QLabel(m_helpOverlay);
    helpTextLbl->setStyleSheet(
        "color: #ffffff;"
        "font-size: 32px;"
    );
    dialogLayout->addWidget(helpTextLbl);

    // Style the dialog background to match your teal theme
    m_helpOverlay->setStyleSheet("QDialog { background-color: rgb(46,137,137); }");
    m_helpOverlay->installEventFilter(this);
    m_helpOverlay->hide();
    // Wire up the '/' shortcut
    QShortcut *shortcuth = new QShortcut(QKeySequence(Qt::Key_Slash), this);
    QObject::connect(shortcuth, &QShortcut::activated, this, [this](){
        if (m_helpOverlay->isVisible()) {
            m_helpOverlay->hide();
        } else {
            // Find the label inside the dialog and update text
            QLabel *lbl = m_helpOverlay->findChild<QLabel*>();
            if (lbl) {
                lbl->setText(getCurrentHotKeyHelp());
            }

            m_helpOverlay->adjustSize();

            // Center on screen
            QRect screenGeometry = QGuiApplication::primaryScreen()->availableGeometry();
            int x = (screenGeometry.width() - m_helpOverlay->width()) / 2;
            int y = (screenGeometry.height() - m_helpOverlay->height()) / 2;
            m_helpOverlay->move(x, y);

            m_helpOverlay->show();
            m_helpOverlay->raise();
        }
    });


    QShortcut *shortcutl = new QShortcut(QKeySequence(Qt::Key_L), this);
    QObject::connect(shortcutl, &QShortcut::activated, this, &MainWindow::on_actionLoad_Interferogram_triggered);

    QShortcut *shortcut2 = new QShortcut(QKeySequence(Qt::Key_S), this);
    QObject::connect(shortcut2, &QShortcut::activated, this, &MainWindow::on_actionSave_Wavefront_triggered);


    connect(m_dftTools,&DFTTools::doDFT,m_dftArea,&DFTArea::doDFT);

    settingsDlg = Settings2::getInstance();
    connect(settingsDlg->m_igram, &settingsIGram::igramLinesChanged, m_igramArea, &IgramArea::igramOutlineParmsChanged);
    connect(settingsDlg->m_general, &SettingsGeneral2::updateContourPlot, m_contourView, &contourView::updateRuler);

    QSettings settings;
    spdlog::get("logger")->trace("qSettings stored at: {}", settings.fileName().toStdString());

    restoreState(settings.value("MainWindow/windowState").toByteArray());
    restoreGeometry(settings.value("geometry").toByteArray());
    connect(m_dftArea,&DFTArea::selectDFTTab, this, &MainWindow::selectDftTab);
    connect(ui->tabWidget,&QTabWidget::currentChanged,this, &MainWindow::mainTabChanged);
    tabifyDockWidget(ui->outlineTools, m_dftTools);
    setTabPosition(Qt::RightDockWidgetArea, QTabWidget::West);
    setTabShape(QTabWidget::Triangular);
    ui->tabWidget->setTabShape(QTabWidget::Triangular);
    tabifyDockWidget(m_dftTools,m_contourTools);
    tabifyDockWidget(m_contourTools,m_surfTools);
    //tabifyDockWidget(m_contourTools,m_vortexTools);
    //tabifyDockWidget(m_vortexDebugTool,m_metrics);
    ui->outlineTools->show();
    ui->outlineTools->raise();
    ui->useExistingAsGuide->setChecked(settings.value("useGuideOutline", false).toBool());
    ui->autoTraceCB->setChecked(settings.value("autoOutline", false).toBool());
    ui->scanMargin->setValue( settings.value("outlineScanRange",40).toInt());
    // setup auto outline controls.
    zernEnables = std::vector<bool>(Z_TERMS, true);

    //disable first 8 enables except for astig
    // enable first 8 nulls except for astig
    for (int i = 0; i < 8; ++ i)
    {
        if (i == 4 || i == 5)
            continue;
        zernEnables[i] = false;
    }

    connect(m_surfaceManager, &SurfaceManager::rocChanged,this, &MainWindow::rocChanged);
    connect(m_mirrorDlg, &mirrorDlg::newPath,this, &MainWindow::newMirrorDlgPath);
    progBar = new QProgressBar(this);

    status1 = new QLabel();
    status2 = new QLabel();
    status3 = new QLabel();
    ui->statusBar->addWidget(status1);
    ui->statusBar->addWidget(status3);
    ui->statusBar->addPermanentWidget(status2,2);
    ui->statusBar->addPermanentWidget(progBar,1);
    QStringList args = QCoreApplication::arguments();

    // setup color channel selection controls
    ui->autoChannel->setChecked(settings.value("colorChannelUseAuto", true).toBool());
    ui->greenChannel->setChecked(settings.value("colorChannelUseGreen",false).toBool());
    ui->redChannel->setChecked(settings.value("colorChannelUseRed", false).toBool());
    ui->blueChannel->setChecked(settings.value("colorChannelUseBlue", false).toBool());
    ui->showColorIgram->setChecked(settings.value("colorChannelShowColor", false).toBool());

    openWaveFrontonInit(args);
    // AR: the hot key help is no longer shown on startup; '/' still opens it.
}

bool MainWindow::eventFilter(QObject *obj, QEvent *event) {
    if (obj == m_helpOverlay && event->type() == QEvent::KeyPress) {
        QKeyEvent *keyEvent = static_cast<QKeyEvent*>(event);
        // If the user hits '/' or 'Escape' while the help is open, hide it!
        if (keyEvent->key() == Qt::Key_Slash || keyEvent->key() == Qt::Key_Escape) {
            m_helpOverlay->hide();
            return true; // Event handled
        }
    }
    return QMainWindow::eventFilter(obj, event);
}
void MainWindow::importIgram() {
    QSettings set;

    if (set.value("importIgramOpenMostRecent", true).toBool()){
        QString dirPath = set.value("importIgramPath",".").toString();
        QDir dir(dirPath);
        QStringList filters;
        filters << "*.png" << "*.jpg" << "*.jpeg" << "*.bmp" << "*.gif"; // Add more image formats if needed
        for (const QString &e : RawImage::extensions())      // include camera RAW files
            filters << ("*." + e);

        dir.setNameFilters(filters);
        dir.setFilter(QDir::Files | QDir::Readable);
        QFileInfoList fileList = dir.entryInfoList(QDir::Files | QDir::NoDotAndDotDot, QDir::Time | QDir::Reversed);

        if (fileList.isEmpty())
            return;

       loadFile( fileList.last().filePath());
    }
    else on_actionLoad_Interferogram_triggered();

}
QString MainWindow::getCurrentHotKeyHelp() const {
    int currentTab = ui->tabWidget->currentIndex();

    auto row = [](const QString &key, const QString &desc) {
        return QString("<tr><td> <b>%1</b></td><td align=\"center\">&nbsp;&nbsp;%3&nbsp;&nbsp;</td><td>%2</td></tr>")
               .arg(key, desc)
                .arg((key == "") ? "":"-");
    };

    if (currentTab == 2) {
        return R"(<h1>Hot Keys - for results tab</h1>)"
               "<table cellspacing=\"0\" cellpadding=\"4\">" +
                   row("i", "Load most recent igram from URL Directory.") +
                   row("l", "Load igram from file system.") +
                   row("u", "Load igram from url stream.") +
                   row("s", "Save selected wave fronts.") +
               "</table>"
               "<br><br>"
               "<b>/</b>&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;-&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;Toggle to display\\hide this";
    }
    if (currentTab == 1){
        return R"(<h1>Hot Keys - for Analysis (DFT) tab</h1>)"
               "<table cellspacing=\"0\" cellpadding=\"4\">" +
                   row("f", "fit to window") +
                   row("+", "zoom in") +
                   row("-", "zoom out") +
                   row("","")+
                   row("mouse wheel", "zoom in\\out")+

               "</table>"
               "<br><br>"
               "<b>/</b>&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;-&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;Toggle to display\\hide this";
    }

    else if (currentTab == 0) {
        return R"(<h1>Hot Keys - for igram tab</h1>)"
               "<table cellspacing=\"0\" cellpadding=\"4\">" +
                row("e", "show Edge zoom")+
                row("f", "show zoomed out") +
                row("h", "Toggle outline display") +

                row("","")+
                row("i", "Load most recent igram from URL Directory.") +
                row("l", "Load igram from file system.") +
                row("u", "Load igram from url stream.") +
                row("arrow keys", "move outline one pixel")+

               "</table>"
               "<br>"
                "<h2>Mouse Controls</h2>"
                "<table cellspacing=\"0\" cellpadding=\"4\">" +
                row("left click drag","start outline and drag to other side of mirror")+
                row("shift left click drag", "move outline")+
                row("ctrl wheel"," increse \\ decrease outline diameter")+
                row("wheel", "zoom igram image")+
               "<br><br>"
               "<b>/</b>&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;-&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;Toggle to display\\hide this";
    }

    return "<h1>Hot Keys</h1><p>No active hot keys for this view.</p>";
}
int showmem(const QString &t);
void MainWindow::openWaveFrontonInit(QStringList args){
    QProgressDialog pd("    Loading wavefronts in progress.", "Cancel", 0, 100);
    EscapeCancel::Busy escBusy;     // Escape stops it also when the dialog has no focus
    pd.setRange(0, args.size());
    if (args.length()> 0)
        pd.show();
    m_surfaceManager->initWaveFrontLoad();
    int cnt = 0;

    foreach( QString arg, args){
        //int mem = showmem("loading");

//        if (mem< memThreshold){
//            int resp = QMessageBox::warning(0,"low on memory", "Do you want to continue?", QMessageBox::Yes|QMessageBox::No);
//            if (resp == QMessageBox::No)
//               break;
//        }
        qApp->processEvents();
        if (pd.wasCanceled() || EscapeCancel::requested())
            break;

        if (arg.endsWith(".wft", Qt::CaseInsensitive) || arg.endsWith(".npz",Qt::CaseInsensitive)){
            pd.setLabelText(arg);
            try {
            m_surfaceManager->loadWavefront(arg);
            }
            catch (int i){
                break;
            }
            pd.setValue(++cnt);

        }
    }

    ui->tabWidget->setCurrentIndex(2);


}

void MainWindow::closeEvent(QCloseEvent *event)
{
    QSettings settings;
    settings.setValue("geometry", saveGeometry());
    settings.setValue("windowState", saveState());
    QMainWindow::closeEvent(event);
    QWidget::closeEvent(event);
}

MainWindow::~MainWindow()
{
    spdlog::get("logger")->trace("MainWindow::~MainWindow");
    if(m_cameraCalibWizard != nullptr){
        m_cameraCalibWizard->close();
    }
    delete m_colorChannels;
    delete m_intensityPlot;
    delete m_ogl;
    userMapDlg->close();
    mirrorDlg::get_Instance()->close();
    settingsDlg->close();
    delete settingsDlg;
    delete ui;
}


void MainWindow::mainTabChanged(int ndx){

    switch(ndx){

    case 0:
        ui->outlineTools->show();
        ui->outlineTools->raise();
        break;
    case 1: //dft
        m_dftTools->show();
        m_dftTools->raise();
        break;
    case 2: //surface
        m_surfTools->show();
        m_surfTools->raise();
        break;
    case 3:
    {
        SimulationsView *sv = SimulationsView::getInstance(0);
        if (sv->needs_drawing){
            sv->on_MakePB_clicked();
            //QApplication::restoreOverrideCursor();
        }
        break;
    }
    case 4:
    {
        foucaultView *fv = foucaultView::get_Instance();
        if (fv->needsDrawing) {
            fv->on_makePb_clicked();

        }
    }
        break;
    }
}

void MainWindow::openRecentFile()
{
    QAction *action = qobject_cast<QAction *>(sender());
    if (action)
        loadFile(action->data().toString());
}


// The green "OK" of Abracadabra stays on until a new interferogram is loaded.
void MainWindow::hideAbracadabraOk()
{
    QAction *okAction = ui->toolBar->findChild<QAction *>("abracadabraOkAction");
    if (okAction)
        okAction->setVisible(false);
}

bool MainWindow::loadFile(const QString &fileName)
{
    hideAbracadabraOk();
    m_igramArea->openImage(fileName);
    ui->SelectOutSideOutline->setChecked(true);
    setCurrentFile(fileName);
    return true;
}
void MainWindow::setCurrentFile(const QString &fileName)
{
    curFile = fileName;
    setWindowFilePath(curFile);
    QSettings settings;
    QStringList files = settings.value("recentFileList").toStringList();
    files.removeAll(fileName);
    files.prepend(fileName);
    while (files.size() > MaxRecentFiles)
        files.removeLast();

    settings.setValue("recentFileList", files);
    foreach (QWidget *widget, QApplication::topLevelWidgets()) {
        MainWindow *mainWin = qobject_cast<MainWindow *>(widget);
        if (mainWin)
            mainWin->updateRecentFileActions();
    }
}

void MainWindow::updateRecentFileActions()
{
    QSettings settings;
    QStringList files = settings.value("recentFileList").toStringList();

    int numRecentFiles = qMin(files.size(), (int)MaxRecentFiles);

    for (int i = 0; i < numRecentFiles; ++i) {
        QString text = tr("&%1 %2").arg(i + 1).arg(strippedName(files[i]));
        recentFileActs[i]->setText(text);
        recentFileActs[i]->setData(files[i]);
        recentFileActs[i]->setVisible(true);
    }
    for (int j = numRecentFiles; j < MaxRecentFiles; ++j)
        recentFileActs[j]->setVisible(false);

    separatorAct->setVisible(numRecentFiles > 0);
}

QString MainWindow::strippedName(const QString &fullFileName)
{
    return QFileInfo(fullFileName).fileName();
}

void MainWindow::on_actionLoad_Interferogram_triggered()
{
    QSettings settings;
    QString lastPath = settings.value("lastPath",".").toString();
    QFileDialog dialog(this, tr("Open File"), lastPath);
    dialog.setFileMode(QFileDialog::ExistingFiles);
    dialog.setAcceptMode(QFileDialog::AcceptOpen);
    // the QT default extension are obtained by doing
    // `for(const QByteArray &mimeTypeName : QImageReader::supportedMimeTypes())`
    // `   mimeTypeFilters.append(mimeTypeName);`
    // `dialog.setMimeTypeFilters(mimeTypeFilters);`
    // `qDebug() << dialog.nameFilters();`
    // manually added upper case and first char upper case
    const QStringList filters({"Image files (*.bmp *.dib *.BMP *.DIB *.Bmp *.Dib *.gif *.GIF *.Gif *.jpg *.jpeg *.jpe *.JPG *.JPEG *.JPE *.Jpg *.Jpeg *.Jpe*.png *.PNG *.Png*.svg *.SVG *.Svg*.svgz *.SVGZ *.Svgz*.ico *.ICO *.Ico*.pbm *.PBM *.Pbm*.pgm *.PGM *.Pgm*.ppm *.PPM *.Ppm*.xbm *.XBM *.Xbm*.xpm *.XPM *.Xpm)",
                           "Camera RAW files (" + RawImage::nameFilter() + ")",
                           "Any files (*)"
                          });
    dialog.setNameFilters(filters);
    ui->SelectObsOutline->setChecked(false);
    ui->useAnnulust->hide();
    if (dialog.exec()){
        if (dialog.selectedFiles().size() == 1){
            loadFile(dialog.selectedFiles().constFirst());
        }
        else{
            m_igramsToProcess = dialog.selectedFiles();
            Batch_Process_Interferograms();
        }
    }

}

void MainWindow::createActions()
{
    for (int i = 0; i < MaxRecentFiles; ++i) {
        recentFileActs[i] = new QAction(this);
        recentFileActs[i]->setVisible(false);
        connect(recentFileActs[i], &QAction::triggered,
                this, &MainWindow::openRecentFile);

    }
}
//Crop button
void MainWindow::on_pushButton_5_clicked()
{
    m_igramArea->crop();
    // make sure current boundary is the outside one.
    ui->SelectOutSideOutline->setChecked(true);
    ui->SelectObsOutline->setChecked(false);

}


void MainWindow::on_pushButton_8_clicked()
{
    m_igramArea->deleteOutline();
}

void MainWindow::on_pushButton_7_clicked()
{
    m_igramArea->readOutlines();
}

void MainWindow::enableShiftButtons(bool enable){
    ui->shiftDown->setEnabled(enable);
    ui->ShiftUp->setEnabled(enable);
    ui->shiftLeft->setEnabled(enable);
    ui->shiftRight->setEnabled(enable);
}
void MainWindow::createDockWindows(){

    m_contourTools->setAllowedAreas(Qt::LeftDockWidgetArea | Qt::RightDockWidgetArea);
    m_dftTools->setAllowedAreas(Qt::LeftDockWidgetArea | Qt::RightDockWidgetArea);
    metrics = metricsDisplay::get_instance(this);
    metrics->setWindowTitle(QString("metrics      DFTFringe %1").arg(APP_VERSION));
    zernTablemodel = metrics->tableModel;
    addDockWidget(Qt::LeftDockWidgetArea, m_outlineHelp);
    addDockWidget(Qt::LeftDockWidgetArea, m_outlinePlots);
    addDockWidget(Qt::RightDockWidgetArea, m_regionsEdit);
    splitDockWidget(m_regionsEdit, ui->outlineTools, Qt::Vertical);
    addDockWidget(Qt::RightDockWidgetArea, m_dftTools);
    addDockWidget(Qt::RightDockWidgetArea, m_contourTools);
    addDockWidget(Qt::RightDockWidgetArea, m_surfTools);
    addDockWidget(Qt::LeftDockWidgetArea,  metrics);
    addDockWidget(Qt::LeftDockWidgetArea, m_vortexDebugTool);
    ui->menuView->addAction(m_dftTools->toggleViewAction());
    ui->menuView->addAction(ui->outlineTools->toggleViewAction());
    ui->menuView->addAction(m_contourTools->toggleViewAction());
    ui->menuView->addAction(m_surfTools->toggleViewAction());
    ui->menuView->addAction(metrics->toggleViewAction());
    ui->menuView->addAction(m_vortexDebugTool->toggleViewAction());
    ui->menuView->addAction(m_outlineHelp->toggleViewAction());
    ui->menuView->addAction(m_outlinePlots->toggleViewAction());
    m_outlineHelp->hide();
    metrics->hide();
    m_vortexDebugTool->hide();
    m_outlinePlots->hide();
}
void MainWindow::updateMetrics(wavefront& wf){
    metrics->setName(wf.name);
    metrics->mDiam->setText(QString("%1").arg(wf.diameter, 6, 'f', 3));
    metrics->mROC->setText(QString("%1").arg(wf.roc, 6, 'f', 3));
    const double  e = 2.7182818285;
    metrics->mRMS->setText(QString("<b><FONT FONT SIZE = 12>%1</b>").arg(wf.std, 6, 'f', 3));
    double st =(2. *M_PI * wf.std);
    st *= st;
    double Strehl = pow(e, -st);
    metrics->mStrehl->setText(QString("<b><FONT FONT SIZE = 12>%1</b>").arg(Strehl, 6, 'f', 3));
    QString ztitle("Zernike Values");
    if (m_mirrorDlg->m_useAnnular){
        ztitle = QString("Annular Zernike values %1% center hole").arg(100 * m_mirrorDlg->m_annularObsPercent, 6, 'f',1);
    }
    metrics->setZernTitle(ztitle);
    double z8 = zernTablemodel->values[8];
    double BestSC;
    if (m_mirrorDlg->doNull && wf.useSANull){
        BestSC = z8/m_mirrorDlg->z8;
    }
    else {
        BestSC = m_mirrorDlg->cc +z8/m_mirrorDlg->z8;
    }
    metrics->setOutputLambda(outputLambda);

    metrics->setWavePerFringe(m_mirrorDlg->fringeSpacing, m_mirrorDlg->lambda);
    if (m_mirrorDlg->doNull)
        metrics->mCC->setText(QString("<FONT FONT SIZE = 7>%1").arg(BestSC, 6 ,'f', 3));
    else {
        metrics->mCC->setText("NA");
    }
    if (m_mirrorDlg->isEllipse()){
        metrics->mCC->setText("NA");
        metrics->mROC->setText("NA");
    }
    m_outlineHelp->hide();
    metrics->show();
}

void MainWindow::on_actionLoad_outline_triggered()
{
    m_igramArea->readOutlines();
}

void MainWindow::on_ShiftUp_clicked()
{
    m_igramArea->shiftUp();
}

void MainWindow::on_shiftLeft_clicked()
{
    m_igramArea->shiftLeft();
}

void MainWindow::on_shiftDown_clicked()
{
    m_igramArea->shiftDown();
}

void MainWindow::on_shiftRight_clicked()
{
    m_igramArea->shiftRight();
}
int MainWindow::getCurrentTab(){
    return ui->tabWidget->currentIndex();
}
void MainWindow::setTab(int ndx){
    ui->tabWidget->setCurrentIndex(ndx);
}
void MainWindow::selectDftTab(){

    ui->tabWidget->setCurrentIndex(1);
}

void MainWindow::updateChannels(const cv::Mat &img){


    if (m_showChannels){
        m_colorChannels->setImage(img);
        m_colorChannels->show();
    }

    if (m_showIntensity){
        m_intensityPlot->setIgram(img);
        m_intensityPlot->show();
    }
}

QStringList MainWindow::SelectWaveFrontFiles(){
    QSettings settings;
    QString lastPath = settings.value("lastPath",".").toString();

    QFileDialog dialog(this, "load wave front file", lastPath, tr("wft(*.wft)"));
    dialog.setFileMode(QFileDialog::ExistingFiles);
    dialog.setNameFilter(tr("wavefront files (*.wft *.npz)"));

    if (dialog.exec()) {
        QStringList fileNames = dialog.selectedFiles();
        if (fileNames.size() > 0){
            QFileInfo info(fileNames[0]);
            lastPath = info.absolutePath();
            settings.setValue("lastPath",lastPath);
            return dialog.selectedFiles();
        }
    }
    return QStringList();
}

void MainWindow::on_actionRead_WaveFront_triggered()
{
    QStringList fileNames = SelectWaveFrontFiles();
    this->setCursor(Qt::WaitCursor);
    QApplication::processEvents();
    openWaveFrontonInit(fileNames);
    this->setCursor(Qt::ArrowCursor);
    ui->tabWidget->setCurrentIndex(2);

}
/*
fields = l.split()
if fields[0] == 'outside':
    el = Bounds.Circle(float(fields[2]), float(fields[3]), float(fields[4]))

elif fields[0] == 'DIAM':
    diam = float(fields[1])
elif fields[0] == 'ROC':
    roc = float(fields[1])
elif fields[0] == 'Lambda':
    iLambda = float(fields[1])
    pass
elif fields[0] == 'obstruction':
    obs = Bounds.Circle(float(fields[2]), float(fields[3]), float(fields[4]))

if not el:
*/

void MainWindow::on_actionPreferences_triggered()
{
    settingsDlg->show();
}



void MainWindow::on_actionMirror_triggered()
{
    m_mirrorDlg->show();
}


wavefront* MainWindow::getCurrentWavefront()
{
    return m_surfaceManager->m_wf;
}
void MainWindow::on_actionSave_outline_triggered()
{
       m_igramArea->saveOutlines();
}
void MainWindow::on_saveOutline_clicked()
{
    m_igramArea->saveOutlines();
}

//void MainWindow::on_actionSimulated_interferogram_triggered()
//{
//    m_igramArea->generateSimIgram();
//}

void MainWindow::on_actionPrevious_Wave_front_triggered()
{
    m_surfaceManager->previous();
}

void MainWindow::on_actionNext_Wave_Front_triggered()
{
    m_surfaceManager->next();
}

void MainWindow::on_actionDelete_wave_front_triggered()
{
    m_surfaceManager->deleteCurrent();
}


void MainWindow::on_actionSave_Wavefront_triggered()
{
    m_surfaceManager->SaveWavefronts(false);
}
void MainWindow::showMessage(const QString &msg, int id){

    switch(id){
    case 1:
        status1->setText(msg);
        break;
    case 2:
        status2->setText(QString("      ") + msg);
        break;
    case 3:
        status3->setText(msg);
        break;
    }


}

void MainWindow::diameterChanged(double v){
    m_mirrorDlg->on_diameter_Changed(v);
}
void MainWindow::rocChanged(double v){
    m_mirrorDlg->on_roc_Changed(v);
}



void MainWindow::on_SelectOutSideOutline_clicked(bool checked)
{
    m_igramArea->SideOutLineActive( checked);
    m_regionsEdit->hide();
    ui->useAnnulust->hide();
}

void MainWindow::on_SelectObsOutline_clicked(bool checked)
{
    ui->useAnnulust->show();
    m_igramArea->CenterOutlineActive(checked);
    m_regionsEdit->hide();
}
//Outline Done button
void MainWindow::on_pushButton_clicked()
{
    if (!m_inBatch)
        m_igramArea->nextStep();
    else {
        m_OutlineDoneInBatch = true;
    }
    ui->SelectOutSideOutline->setChecked(true);
}
void MainWindow::skipBatchItem()
{
    m_OutlineDoneInBatch = true;
    m_skipItem = true;
    m_batchMakeSurfaceReady = true;
    if (batchIgramWizard::autoCb->isChecked()){
        batchConnections(false);
    }
}

void MainWindow::on_showChannels_clicked(bool checked)
{
    m_showChannels = checked;
    if (checked){
        m_colorChannels->setImage(m_igramArea->qImageToMat(m_igramArea->igramColor));
        m_colorChannels->show();
    }
    else
        m_colorChannels->close();
}
void MainWindow::imageSize(const QString &txt){
    ui->igramSize->setText(txt);
}

void MainWindow::on_showIntensity_clicked(bool checked)
{
    m_showIntensity = checked;
    if (checked){
        m_intensityPlot->setIgram(m_igramArea->qImageToMat(m_igramArea->igramColor));
        m_intensityPlot->show();
    }
    else
        m_intensityPlot->close();
}
void MainWindow::newMirrorDlgPath(const QString &path){
    QFileInfo info(path);
    QSettings settings;
    settings.setValue("lastPath",info.path());
}
//make a simulated wavefront based on zernike values
#define TSIZE 200
void MainWindow::on_actionWavefront_triggered()
{
    simIgramDlg &dlg = *simIgramDlg::get_instance();

    dlg.setWindowTitle("Wavefront terms");
    if (!dlg.exec())
        return;
    int border = 3;
    int wx = dlg.size + 2 * border;

    double rad = (double)(wx-1)/2.;
    double xcen = rad;
    double ycen = rad;


    rad -= border;
    cv::Mat result = zernikeProcess::get_Instance()->makeSurfaceFromZerns(border, false);
    m_surfaceManager->createWaveFrontFromPhaseMap(result,
                                                CircleOutline(QPointF(xcen,ycen),rad),
                                                CircleOutline(QPointF(0,0),0),
                                                QString("Simulated_Wavefront"), WavefrontOrigin::Simulation);
}

void MainWindow::on_actionIgram_triggered()
{
    m_igramArea->generateSimIgram();
}

void MainWindow::on_actionSave_interferogram_triggered()
{
    m_igramArea->save();
}

void MainWindow::on_actionSave_screen_triggered()
{
    QSettings set;
    QString path = set.value("saveImagePath").toString();
    QFile fn(path);
    QFileInfo info(fn.fileName());
    QString dd = info.dir().absolutePath();
    const QList<QByteArray> imageFormats = QImageWriter::supportedImageFormats();
    QStringList filter;
    if ( imageFormats.size() > 0 )
    {
        QString imageFilter( tr( "Images" ) );
        imageFilter += " (";
        for ( int i = 0; i < imageFormats.size(); i++ )
        {
            if ( i > 0 )
                imageFilter += " ";
            imageFilter += "*.";
            imageFilter += imageFormats[i];
        }
        imageFilter += ")";

        filter += imageFilter;
    }
    QString fName = QFileDialog::getSaveFileName(0,
        tr("Save screen"), dd + "//DFTScreen.jpg",filter.join( ";;" ));


    if (fName.isEmpty())
        return;
    set.setValue("saveImagePath", fName);
    QImage image( this->size(), QImage::Format_ARGB32 );


    QImage SurfaceImage = m_ogl->m_surface->render(1000,1000);

    QPainter painter( &image );

    this->render( &painter);

    painter.setPen(QPen(Qt::red,5));
    // want to place the ogl widget back into the main window.
    // get the topleft of the ogl but it's parent is not the main window
    QPoint ml = this->mapToGlobal(QPoint (0,0));
    QRect widgetRect = m_ogl->m_container->geometry();
    QPoint tl = m_ogl->m_container->mapToGlobal(QPoint(0,0));
    QPoint offset = tl-ml;


    widgetRect.moveTopLeft(offset);

    painter.drawImage(widgetRect, SurfaceImage);


    painter.end();


    image.save( fName, QFileInfo( fName ).suffix().toLatin1() );

}

void MainWindow::on_actionWave_Front_Inspector_triggered()
{
    m_surfaceManager->inspectWavefront();
}

void MainWindow::on_actionUser_Color_Map_triggered()
{
    userMapDlg->show();
}

void MainWindow::on_actionSave_nulled_smoothed_wavefront_triggered()
{
        m_surfaceManager->SaveWavefronts(true);
}

void MainWindow::on_minus_clicked()
{
    m_igramArea->decrease();
}

void MainWindow::on_pluss_clicked()
{
    m_igramArea->increase();
}

void MainWindow::on_actionTest_Stand_Astig_Removal_triggered()
{
    m_surfaceManager->computeTestStandAstig();
}


void MainWindow::on_reverseGammaCB_clicked(bool checked)
{
    emit gammaChanged(checked, ui->gammaValue->text().toDouble());
}


void MainWindow::on_actionSubtract_wave_front_triggered()
{
    m_surfaceManager->subtractWavefronts();
}

void MainWindow::on_actionSave_PDF_report_triggered()
{
    m_surfaceManager->report();
}


void MainWindow::on_actionHelp_triggered()
{
    QString link = qApp->applicationDirPath() + "/res/Help/help.html";
    QDesktopServices::openUrl(QUrl(link));

}

void MainWindow::on_actionAbout_triggered()
{

    QMessageBox::information(this, "___________________________________________________________________________About",
                            QString("<html><body><h1>DFTFringe version %1</h1>").arg(APP_VERSION)+
                             "<p>This program was compiled using:<ul><li>"
                             "Qt version " + QT_VERSION_STR + " </li>"
                    #if defined(__GNUC__) && defined(__VERSION__)
                        #if defined(__clang__)
                             "<li> Compiled with clang " + __VERSION__ + "</li>"
                        #elif defined(__llvm__)
                             "<li> Compiled with llvm-gcc " + __VERSION__ + "</li>"
                        #elif defined(__MINGW64__)
                             "<li> Compiled with MinGW-w64 64bit " + QString::number(__MINGW64_VERSION_MAJOR) + "." + QString::number(__MINGW64_VERSION_MINOR) + " GCC " + __VERSION__ +"</li>"
                        #elif defined(__MINGW32__)
                             "<li> Compiled with MinGW32 " + QString::number(__MINGW32_VERSION_MAJOR) + "." + QString::number(__MINGW32_VERSION_MINOR) + " GCC " + __VERSION__ +"</li>"
                        #else
                             "<li> Compiled with GCC " + __VERSION__ + "</li>"
                        #endif
                    #elif defined(_MSC_FULL_VER)
                             "<li> Compiled with Microsoft Visual Studio " + QString::number(_MSC_FULL_VER) + "</li>"
                    #else
                             "<li> Compiled with unknown compiler (please report to add support)</li>"
                    #endif
                             "<li> OpenCV " + CV_VERSION + "</li>"
                             "<li> QWT " + QWT_VERSION_STR + ", armadillo " + QString::fromStdString(arma::arma_version::as_string()) + ", Lapack, BLAS</li></ul></p>"
                             "<h3>Credits</h3>"
                             "<ul><li>Mike Peck for<ul><li>Researching and explaining FFT algorithm.</li>"
                             "<li>Researching and explaining Unwrap and annular algorithms.</li></li>"
                             "<li>Steve Koehler for much help with Vortex implementation.</li>"
                             "<li>Dave Rowe for starting the Interferometry group and publishig the initial program.</li>"
                             "<li>Kieran Larken for deriving and publishing the Vortex Transform.</li>"
                             "<li>Jim Burrows for developing the original diffract program which used FFT for Foucault Simulation."
                             "</ul>"
                             "<li><a href=\"https://groups.io/g/Interferometry\"><span style=\" text-decoration: underline; color:#0000ff;\">Additional help at Interferometry Forum</span></a></li>"

                             "</body></html>");
}

void MainWindow::on_actionVideos_triggered()
{
    QString link = "https://www.youtube.com/channel/UCPj57WFSSLpVqPir7Im-kiw";
    QDesktopServices::openUrl(QUrl(link));

}

void MainWindow::on_undo_pressed()
{
    m_igramArea->undo();
}

void MainWindow::on_Redo_pressed()
{
    m_igramArea->redo();
}

void MainWindow::on_pushButton_clicked(bool checked)
{
    m_igramArea->hideOutline(checked);
}

void MainWindow::setHiddenCheckbox(bool checked)
{
    ui->checkBox->setChecked(checked);
}


void MainWindow::on_checkBox_clicked(bool checked)
{
    m_igramArea->hideOutline(checked);
}
#include "nullvariationdlg.h"
void MainWindow::on_actionError_Margins_triggered()
{
    nullVariationDlg dlg;
    dlg.exec();
}
void MainWindow::batchMakeSurfaceReady(){
    m_batchMakeSurfaceReady = true;
}
void MainWindow::batchFinished(int ){
    batchConnections(false);
}

void MainWindow::batchConnections(bool flag){
    qDebug() << "BatchConnection " << flag;
    if (flag){
        m_inBatch = true;
        disconnect(m_dftTools, &DFTTools::makeSurface, m_dftArea, &DFTArea::makeSurface);
        connect(m_dftTools, &DFTTools::makeSurface, this, &MainWindow::batchMakeSurfaceReady);
        connect(batchIgramWizard::saveZerns, &QAbstractButton::pressed, this, &MainWindow::saveBatchZerns);
    }
    else {
        m_inBatch = false;
        connect(m_dftTools, &DFTTools::makeSurface, m_dftArea, &DFTArea::makeSurface);
        disconnect(m_dftTools, &DFTTools::makeSurface, this, &MainWindow::batchMakeSurfaceReady);
        disconnect(batchIgramWizard::saveZerns, &QAbstractButton::pressed, this, &MainWindow::saveBatchZerns);
    }
}
void MainWindow::saveBatchZerns(){
    QSettings set;
    QString path = set.value("lastPath",".").toString();
    QFile fn(path);

    QString fName = QFileDialog::getSaveFileName(0,
        tr("Save Zernike values"), path + "//Zerns.csv",0,0,QFileDialog::DontConfirmOverwrite);


    if (fName.isEmpty())
        return;
    QFile f(fName);
    QTextStream out(&f);
    if (f.open(QIODevice::WriteOnly | QIODevice::Append)) {
        QStringList dirs = path.split("/");
        out << Qt::endl << Qt::endl;

        foreach(QVector<QString>   zerns, batchZerns){
            out << dirs[dirs.size()-1] + "/" + zerns[0];
            for (int i = 1; i < zerns.size(); ++i){

                out << "," << zerns[i];
            }
            out << Qt::endl;
        }
    }
}


void MainWindow::batchProcess(QStringList fileList){
    m_contourView->getPlot()->blockSignals(true);
    QSettings settings;
    bool shouldBeep = settings.value("RMSBeep>", true).toBool();
    QApplication::setOverrideCursor(Qt::WaitCursor);
    batchIgramWizard::goPb->setEnabled(false);
    batchIgramWizard::addFiles->setEnabled(false);
    batchIgramWizard::skipFile->setEnabled(true);
    m_skipItem = false;
    QApplication::processEvents();
    QFileInfo info(m_igramsToProcess[0]);
    batchWiz->showPlots(batchIgramWizard::showProcessPlots->isChecked());
    QString lastPath = info.absolutePath();
    settings.setValue("lastPath",lastPath);
    int memThreshold = settings.value("lowMemoryThreshold", 300).toInt();
    int last = fileList.size()-1;

    int ndx = 0;
    int cnt = 0;
    int width, height;
    EscapeCancel::Busy escBusy;     // Escape stops the batch after the current interferogram
    foreach(QString fn, fileList){

        QApplication::processEvents();
        if (EscapeCancel::requested()){
            statusBar()->showMessage("Batch stopped (Escape)");
            break;
        }
        batchWiz->select(ndx++);
        int mem = showmem("batch loop++++++++++++++++++++++++++++++");
        if (mem < memThreshold){
            QApplication::beep();
            int resp = QMessageBox::warning(0,"low on memory", "Do you want to continue?", QMessageBox::Yes|QMessageBox::No);
            if (resp == QMessageBox::No)
                break;
        }


        m_OutlineDoneInBatch = false;
        ui->SelectOutSideOutline->setChecked(true);
        m_igramArea->openImage(fn);
        if (batchIgramWizard::autoCb->isChecked() &&
                batchIgramWizard::autoOutlineCenter->isChecked() &&
                m_igramArea->m_center.m_radius == 0){
            m_igramArea->findCenterHole();
        }

        QApplication::processEvents();
        //QObject().thread()->msleep(1000);
        ui->SelectOutSideOutline->setChecked(true);
        if (!batchIgramWizard::autoCb->isChecked()){
            QApplication::restoreOverrideCursor();
            while (m_inBatch && !m_OutlineDoneInBatch && !m_skipItem && !EscapeCancel::requested()) {
                QApplication::processEvents();
            }
            QApplication::setOverrideCursor(Qt::WaitCursor);
        }
        if (m_skipItem){
            cnt++;
            m_skipItem = false;
            continue;
        }
        if (!m_inBatch || EscapeCancel::requested())
            break;

        m_igramArea->nextStep();
        QApplication::processEvents();
        //QObject().thread()->msleep(1000);

        m_batchMakeSurfaceReady = false;
        if (!batchIgramWizard::autoCb->isChecked() && !m_skipItem){
            QApplication::restoreOverrideCursor();
            while (m_inBatch && !m_batchMakeSurfaceReady && !m_skipItem && !EscapeCancel::requested()) {
                QApplication::processEvents();
            }
            QApplication::setOverrideCursor(Qt::WaitCursor);
        }
        if (m_skipItem){
            m_skipItem = false;
            ++cnt;
            continue;
        }
        if (!m_inBatch || EscapeCancel::requested())
            break;

        ui->tabWidget->setCurrentIndex(2);
        m_dftTools->wasPressed = true;
        m_dftArea->makeSurface();
        QApplication::processEvents();
        if (!m_dftArea->success){
            batchConnections(false);
            break;
        }




        qApp->processEvents();
        if (!m_inBatch)
            break;
        if (batchIgramWizard::filterCb->isChecked()){

        }
        wavefront *wf = m_surfaceManager->m_wavefronts.back();

        if (batchWiz->introPage->shouldFilterWavefront(wf->std)){

            m_surfaceManager->deleteCurrent();
            if (shouldBeep) {
                QApplication::beep();
            }
        }
        else{
            QPointF astig(wf->InputZerns[4], wf->InputZerns[5]);
            batchWiz->addAstig(wf->name, astig);
            batchWiz->addRms(wf->name, QPointF(ndx,wf->std));


            QObject().thread()->msleep(1000);

            if (batchIgramWizard::saveFile->isChecked()){
                QSettings settings;
                QString lastPath = settings.value("lastPath","").toString();
                QString fileName = m_surfaceManager->m_wavefronts.back()->name;
                QString file = lastPath + "/" + fileName + ".wft";
                m_surfaceManager->writeWavefront(file, m_surfaceManager->m_wavefronts.back(), false);
            }
            if (batchIgramWizard::makeReviewAvi->isChecked()){

                if (cnt == 0){
                    QSettings settings;
                    QString lastPath = settings.value("lastPath","").toString();
                    width = 800;
                    height = 600;
                    //vw = new VideoWriter;
                    //videoFileName = QFileDialog::getSaveFileName(0, "Save Review video as:", lastPath,"review.avi" );
                    //vw->open(videoFileName.toStdString().c_str(),-1,4,cv::Size(width,height),true);
                    // check if file exists and if yes: Is it really a file and no directory?
                    QString reviewPath = lastPath + "/review";
                    QDir dir(reviewPath);
                    if (!dir.exists())
                        dir.mkpath(reviewPath);
                    //::reviewFileName = videoFileName;
                }
                QImage img = QImage(width,height,QImage::Format_RGB32);
                QImage d3 = m_ogl->m_surface->render(1000,1000).scaled(width/2,height/2);
                QImage dft = m_dftArea->grab().toImage().scaled(width/2, height/2);
                QImage igram = m_igramArea->grab().toImage().scaled(width/2, height/2);
                QImage contour = m_contourView->getPlot()->grab().toImage().scaled(width/2, height/2);
                QPainter painter(&img);
                painter.drawImage(0,0,igram);
                painter.drawImage(width/2,0, dft);
                painter.drawImage(0,height/2, d3);
                painter.drawImage(width/2,height/2,contour);
                painter.setPen(Qt::yellow);
                painter.setBrush(Qt::yellow);
                QFileInfo info(fn);
                double cx = settings.value("lastOutsideCx",0).toDouble();
                double cy = settings.value("lastOutsideCy",0.).toDouble();
                wavefront *wf = m_surfaceManager->m_wavefronts[m_surfaceManager->m_currentNdx];
                QString txt = QString("%1 RMS: %2 outline center x,y: %3, %4").arg(
                                                info.baseName().toStdString().c_str()).arg(
                                                wf->std, 6, 'f', 3).arg(
                                                cx, 6, 'f', 1).arg(
                                                cy, 6, 'f', 1);
                painter.drawText(20,height/2 + 15, txt);
                cv::Mat frame = cv::Mat(img.height(), img.width(),CV_8UC4, img.bits(), img.bytesPerLine()).clone();
                cv::Mat resized;
                cv::resize(frame, resized, cv::Size(width,height));

                //cv::imwrite(file.toStdString().c_str(),resized);
            }
            if (batchIgramWizard::deletePreviousWave->isChecked()){
                QVector<QString> zerns;
                zerns << wf->name;
                for(const double &v : wf->InputZerns){
                    zerns << QString::number(v);
                }

                batchZerns << zerns;

                if (m_surfaceManager->m_wavefronts.size() > 2){
                    m_surfaceManager->m_currentNdx =0;
                    m_surfaceManager->deleteCurrent();
                }
            }
        }
        batchWiz->progressValue(0,last, cnt++);
        qApp->processEvents();

    }
    if (batchIgramWizard::deletePreviousWave->isChecked()){
        batchIgramWizard::saveZerns->setEnabled(true);
        batchIgramWizard::saveZerns->setStyleSheet("background-color: yellow");
        batchIgramWizard::saveZerns->setToolTipDuration(10000);
        QToolTip::showText( batchIgramWizard::saveZerns->mapToGlobal(QPoint(0,20)),batchIgramWizard::saveZerns->toolTip());

    }
    connect(batchWiz->introPage->astigPlot, &astigScatterPlot::waveSeleted, m_surfaceManager, &SurfaceManager::wavefrontDClicked);
    connect(batchWiz->introPage->m_rmsPlot, &rmsPlot::waveSeleted, m_surfaceManager, &SurfaceManager::wavefrontDClicked);
    progBar->reset();
    batchIgramWizard::goPb->setEnabled(true);
    batchIgramWizard::addFiles->setEnabled(true);
    batchIgramWizard::skipFile->setEnabled(false);

    QApplication::restoreOverrideCursor();
    m_contourView->getPlot()->blockSignals(false);

}

void MainWindow::Batch_Process_Interferograms()
{
    hideAbracadabraOk();
    batchWiz = new batchIgramWizard(m_igramsToProcess, this,Qt::Window);
    batchConnections(true);
    //connect(batchIgramWizard::goPb, &QPushButton::pressed, this, &MainWindow::batchProcess);
    connect(batchWiz, &QDialog::finished, this, &MainWindow::batchFinished);
    batchWiz->show();

}

void MainWindow::on_HelpOutlinePb_pressed()
{
    m_outlineHelp->show();
}

void MainWindow::on_actionVersion_History_triggered()
{
    QString link = qApp->applicationDirPath() + "/RevisionHistory.html";
    QDesktopServices::openUrl(QUrl::fromLocalFile(link));
}

void MainWindow::on_actionIterate_outline_triggered()
{
    m_jitterOutlineDlg->show();
}
static bool stopJittering = false;
void MainWindow::stopJitter(){
    stopJittering = true;
}

void MainWindow::startJitter(){
    if (m_igramArea->m_outside.m_radius == 0){
        QMessageBox::warning(this, "Error", "You must first load an interferogram and outline the mirror. and press 'Done'");
        return;
    }
    stopJittering = false;
    int start = m_jitterOutlineDlg->getStart();
    int end = m_jitterOutlineDlg->getEnd();
    int step = m_jitterOutlineDlg->getStep();
    int x = 0;
    int y = 0;
    int rad = 0;

    m_igramArea->openImage(m_igramArea->m_filename);
    CircleOutline  saved = (m_igramArea->m_current_boundry == OutSideOutline) ? m_igramArea->m_outside : m_igramArea->m_center;
    m_jitterOutlineDlg->getProgressBar()->setMinimum(start);
    m_jitterOutlineDlg->getProgressBar()->setMaximum(end);
    for (int delta = start; delta <= end; delta += step){
        m_jitterOutlineDlg->getProgressBar()->setValue(delta);
        switch (m_jitterOutlineDlg->getType()){
        case 1:
            x = delta;
            break;
        case 2:
            y = delta;
            break;
        case 3:
            rad = delta;
            break;
        }

        if (stopJittering)
            break;
        m_igramArea->openImage(m_igramArea->m_filename);
        if (m_igramArea->m_current_boundry == OutSideOutline)
            m_igramArea->m_outside = saved;
        else
            m_igramArea->m_center = saved;

        m_igramArea->increaseValue(rad);
        m_igramArea->shiftoutline(QPointF(x,y));
        qApp->processEvents();
        QObject().thread()->msleep(1000);


        m_igramArea->nextStep();

        m_surfaceManager->m_surface_finished = false;
        ui->tabWidget->setCurrentIndex(2);
        m_dftTools->wasPressed = true;
        m_dftArea->makeSurface();
        qApp->processEvents();
        wavefront *wf = m_surfaceManager->m_wavefronts[m_surfaceManager->m_currentNdx];
        wf->name = QString("x:_%1_Y:_%2_radius:_%3").arg(x).arg(y).arg(rad);
        m_jitterOutlineDlg->status(wf->name);
        m_surfTools->nameChangedN(m_surfaceManager->m_currentNdx, wf->name);
        qApp->processEvents();
        QObject().thread()->msleep(500);
    }
    m_jitterOutlineDlg->getProgressBar()->reset();
    stopJittering = false;

    m_igramArea->openImage(m_igramArea->m_filename);
    if (m_igramArea->m_current_boundry == OutSideOutline)
        m_igramArea->m_outside = saved;
    else
        m_igramArea->m_center = saved;
    m_igramArea->nextStep();
    m_igramArea->openImage(m_igramArea->m_filename);
}

void MainWindow::on_actionLatest_Version_triggered()
{
    QString link = "https://github.com/githubdoe/DFTFringe/releases";
    QDesktopServices::openUrl(QUrl(link));
}

void MainWindow::on_actionShow_Statistics_of_Loaded_wavefronts_triggered()
{
     m_surfaceManager->saveAllWaveFrontStats();
}
void MainWindow::restoreContour(){
    m_contourView->setMinimumHeight(0);
    m_contourView->zoomed = false;
    review->s1->insertWidget(1,m_contourView);
}

void MainWindow::restoreOgl(){
    m_contourView->setMinimumHeight(0);
    review->s1->insertWidget(0,m_ogl);
    m_ogl->enableFullScreen();
}

void MainWindow::restoreProfile(){
    m_profilePlot->zoomed = false;
    review->s2->insertWidget(1,m_profilePlot);
}

void MainWindow::zoomProfile(bool flag){
    if (!flag){
        profileFv->close();
        return;
    }
    profileFv = new QWidget(this, Qt::Window);
    profileFv->setAttribute( Qt::WA_DeleteOnClose );
    connect(profileFv,&QObject::destroyed,this, &MainWindow::restoreProfile);
    QVBoxLayout *l = new QVBoxLayout();
    l->addWidget(m_profilePlot);
    m_profilePlot->setMinimumHeight(300);
    profileFv->setLayout(l);
    profileFv->showMaximized();
}

void MainWindow::zoomContour(bool flag){
    if (!flag){
        contourFv->close();
        return;
    }
    contourFv = new QWidget(this, Qt::Window);
    contourFv->setAttribute( Qt::WA_DeleteOnClose );
    connect(contourFv,&QObject::destroyed,this, &MainWindow::restoreContour);
    QVBoxLayout *l = new QVBoxLayout();
    l->addWidget(m_contourView);
    m_contourView->setMinimumHeight(300);
    contourFv->setLayout(l);
    contourFv->showMaximized();
}

void MainWindow::zoomOgl()
{

    oglFv = new QWidget(this, Qt::Window);
    oglFv->setAttribute( Qt::WA_DeleteOnClose );
    connect(oglFv,&QObject::destroyed,this, &MainWindow::restoreOgl);
    QVBoxLayout *l = new QVBoxLayout();
    //m_ogl->setMinimumHeight(300);
    l->addWidget(m_ogl);
    oglFv->setLayout(l);
    oglFv->showMaximized();
}

void MainWindow::on_edgeZoomCb_clicked(bool checked)
{
    m_igramArea->setZoomMode( (checked) ? EDGEZOOM : NORMALZOOM);
}

void MainWindow::on_actionBath_Astig_Calculator_triggered()
{
    bathAstigDlg dlg;
    dlg.exec();
}
#include "zernikeeditdlg.h"
void MainWindow::on_actionEdit_Zernike_values_triggered()
{
    zernikeEditDlg *dlg = new zernikeEditDlg(m_surfaceManager, this);
    dlg->setWindowFlags(Qt::Tool);
    dlg->setAttribute(Qt::WA_DeleteOnClose);
    dlg->show();
    connect(dlg, &zernikeEditDlg::termCountChanged, metrics, &metricsDisplay::resizeRows);
}

void MainWindow::on_actionSave_Zernike_file_triggered()
{
    // Same as Tools - Edit Zernike values - Import current wavefront - Save to file.
    zernikeEditDlg dlg(m_surfaceManager, this);
    dlg.importCurrentAndSave();
}

// Abracadabra: today's folder of the current mirror -> next number, process, clean with
// Accuracy, average, save .wft/.zrn, difference to the previous record, picture.
//
// With Directions on, a record whose direction folders were taken and renamed (168-0,
// 168-45 ...) but have no <angle>.wft yet is found by the first run, which asks and leaves
// them in m_abraQueue; they are then worked one by one, in direction order, and a new date
// folder next to them (if there is one) last, as the next direction.
//
// With no new date folder at all, the newest record not saved yet (no 0N.wft) is finished,
// Directions on or off: its directions without <angle>.wft are processed (m_abraQueue),
// then a last run (m_abraFinish) removes the stand and saves 0N.  A record in one folder
// renamed already ("12", no 012.wft) is processed in place.
// Record <n> of a mirror is done when its 0<n>.wft is there, every direction folder of it
// (<n>-<angle>) has its <angle>.wft and none of them is newer.  A single record renamed by
// hand to direction 0 (4 -> 4-0) keeps its 04.wft until the record of the directions
// overwrites it.
static bool abraRecordDone(const QDir &mirror, int n)
{
    const QFileInfo rec(mirror.filePath(QString("0%1.wft").arg(n)));
    if (!rec.exists())
        return false;
    const QRegularExpression na(QString("^%1-(\\d+)$").arg(n));
    for (const QFileInfo &fi : mirror.entryInfoList(QDir::Dirs | QDir::NoDotAndDotDot)){
        const QRegularExpressionMatch m = na.match(fi.fileName());
        if (!m.hasMatch())
            continue;
        const QFileInfo w(QDir(fi.absoluteFilePath()).filePath(m.captured(1) + ".wft"));
        if (!w.exists() || w.lastModified() > rec.lastModified())
            return false;
    }
    return true;
}

void MainWindow::on_actionAbracadabra_triggered()
{
    static bool running = false;
    if (running)
        return;
    running = true;
    struct Reset {
        bool &f;
        MainWindow *w;
        ~Reset(){
            f = false;
            w->m_abraQueue.clear();
            w->m_abraForced.clear();
            w->m_abraStart.clear();
            w->m_abraBatch = w->m_abraThenDate = false;
            w->m_abraFinish = -1;
            w->m_abraLastDir.clear();
        }
    } reset{running, this};
    m_abraQueue.clear();
    m_abraForced.clear();
    m_abraStart.clear();
    m_abraBatch = m_abraThenDate = false;
    m_abraFinish = -1;
    // Escape stops it after the current interferogram (the one FFT that runs ends first);
    // the message comes when it has stopped, before Busy ends (reverse order)
    EscapeCancel::Busy busy;
    struct StoppedMessage {
        MainWindow *w;
        ~StoppedMessage(){
            if (!EscapeCancel::requested())
                return;
            w->statusBar()->showMessage("Abracadabra: stopped (Escape)");
            QMessageBox::information(w, "Abracadabra",
                "Abracadabra stopped (Escape).\n\nThe wave fronts made so far stay in the list. "
                "A folder renamed already keeps its new name; the next Abracadabra goes on with it.");
        }
    } stoppedMessage{this};

    // the wave fronts of a direction are saved in its <angle>.wft: they leave the list before
    // the next direction, so that 8 directions of interferograms are not kept in memory
    int before = -1;
    auto dropPrevious = [this, &before](){
        if (before < 0)
            return;
        QList<int> drop;
        for (int i = m_surfaceManager->m_wavefronts.size() - 1; i >= before; --i)
            drop << i;
        if (!drop.isEmpty())
            m_surfaceManager->deleteWaveFronts(drop);
        QApplication::processEvents();
    };
    const int startSize = m_surfaceManager->m_wavefronts.size();

    abracadabraRun();
    if (EscapeCancel::requested())
        return;

    // the queue of the first run: directions not processed yet, the stand and 0N, a date folder
    auto workQueue = [&](){
        if (m_abraQueue.isEmpty() && m_abraFinish < 0)
            return;
        m_abraBatch = true;
        const QStringList queue = m_abraQueue;
        const bool thenDate = m_abraThenDate;
        const int finish = m_abraFinish;
        QRegularExpression numberAngle("^(\\d+)-(\\d+)$");
        // finishing a record: m_abraStart is its mirror folder, the queue may be empty
        const QDir recordDir = finish >= 0 ? QDir(m_abraStart) : QFileInfo(queue.first()).absoluteDir();
        const int recordNum = finish >= 0 ? finish
                            : numberAngle.match(QFileInfo(queue.first()).fileName()).captured(1).toInt();
        auto recordDone = [&recordDir, recordNum](){ return abraRecordDone(recordDir, recordNum); };
        for (const QString &dir : queue){
            if (EscapeCancel::requested() || recordDone())
                return;                     // stopped, or the record was finished (4 directions)
            dropPrevious();
            before = m_surfaceManager->m_wavefronts.size();
            const QString angle = numberAngle.match(QFileInfo(dir).fileName()).captured(2);
            m_abraForced = dir;
            abracadabraRun();
            if (!QFileInfo::exists(QDir(dir).filePath(angle + ".wft")))
                return;                     // it stopped; its message has been shown
        }
        m_abraForced.clear();
        if (EscapeCancel::requested())
            return;
        if (finish >= 0){
            // all directions have their <angle>.wft: the stand and the record 0N (m_abraStart and
            // m_abraFinish tell abracadabraRun() to do only that)
            if (!recordDone()){
                dropPrevious();
                abracadabraRun();
            }
            return;
        }
        if (thenDate && !recordDone()){
            dropPrevious();
            m_abraStart = queue.last();     // the new date folder is found next to the last direction
            abracadabraRun();
        }
    };
    workQueue();

    // Directions on: a direction taken while Abracadabra was working (asked 18.12.2026) is not
    // left for the next press.  After each direction saved (m_abraLastDir) the mirror folder is
    // looked at again: a direction of the record renamed by hand and not processed ("187-45"
    // without 45.wft) first, else a date folder (the oldest first), which abracadabraRun()
    // renames to the next direction.  A folder in which pictures still come in is waited for.
    // A plain number ("188") stays a record of its own and is not taken here.
    if (!QSettings().value("abracadabra directions", false).toBool())
        return;
    if (before < 0)
        before = startSize;             // the wave fronts of the first direction go as well
    const QRegularExpression numberAngle("^(\\d+)-(\\d+)$");
    while (!EscapeCancel::requested() && !m_abraLastDir.isEmpty()){
        const QFileInfo last(m_abraLastDir);
        const QDir mirror = last.absoluteDir();
        const int num = numberAngle.match(last.fileName()).captured(1).toInt();
        if (abraRecordDone(mirror, num))
            break;                      // the stand is removed and 0N saved
        const QString next = abraNextFolder(mirror, num);
        if (next.isEmpty())
            break;
        // asked 21.12.2026: a date folder is taken only after a question; a direction of the
        // record renamed by hand ("187-90" without 90.wft) is processed without one
        {
            const QString name = QFileInfo(next).fileName();
            if (!numberAngle.match(name).hasMatch()){
                statusBar()->showMessage("Abracadabra: new folder " + name);
                // asked 22.12.2026: the space bar takes the pictures with the camera, so it must
                // not answer here - the buttons take no focus; Enter (default Yes), Esc (No) or
                // the mouse answer
                QMessageBox box(QMessageBox::Question, "Abracadabra",
                    QString("Direction %1 is done.\n\nA new folder was found:\n%2\n\n"
                            "Go on with it as the next direction?\n\n"
                            "(Enter = Yes, Esc = No)").arg(last.fileName(), name),
                    QMessageBox::Yes | QMessageBox::No, this);
                box.setDefaultButton(QMessageBox::Yes);
                box.setEscapeButton(QMessageBox::No);
                for (QAbstractButton *b : box.buttons())
                    b->setFocusPolicy(Qt::NoFocus);
                box.exec();
                if (box.clickedButton() != box.button(QMessageBox::Yes)){
                    statusBar()->showMessage("Abracadabra: stopped before " + name);
                    break;
                }
            }
        }
        if (!abraWaitQuiet(next) || EscapeCancel::requested())
            break;
        if (abraRecordDone(mirror, num) || !QFileInfo(next).isDir())
            break;
        dropPrevious();
        before = m_surfaceManager->m_wavefronts.size();
        m_abraQueue.clear();
        m_abraStart.clear();
        m_abraFinish = -1;
        m_abraThenDate = false;
        m_abraBatch = true;             // no questions about the other folders
        m_abraForced = next;
        abracadabraRun();               // clears m_abraLastDir; sets it again if it saved the direction
        m_abraForced.clear();
    }
}

// Abracadabra, Directions on: the next folder to work after a direction of record <num> was
// saved - a direction of it with pictures and without <angle>.wft, else a date folder (any
// name that is not a number, "N-angle" or a retake "N-angle-2"), the oldest first.
static bool abraHasPictures(const QString &dirPath)
{
    static const QStringList ext = {"jpg", "jpeg", "png", "bmp", "tif", "tiff"};
    for (const QFileInfo &fi : QDir(dirPath).entryInfoList(QDir::Files))
        if (ext.contains(fi.suffix().toLower()) || RawImage::isRawFile(fi.absoluteFilePath()))
            return true;
    return false;
}

QString MainWindow::abraNextFolder(const QDir &mirror, int num)
{
    static const QRegularExpression digitsOnly("^\\d+$");
    static const QRegularExpression numberAngle("^(\\d+)-(\\d+)$");
    static const QRegularExpression retake("^\\d+-\\d+\\D");
    auto created = [](const QFileInfo &fi){
        return fi.birthTime().isValid() ? fi.birthTime() : fi.lastModified();
    };
    QFileInfoList pending, dates;
    for (const QFileInfo &fi : mirror.entryInfoList(QDir::Dirs | QDir::NoDotAndDotDot)){
        const QString name = fi.fileName();
        if (retake.match(name).hasMatch() || digitsOnly.match(name).hasMatch())
            continue;
        const QRegularExpressionMatch na = numberAngle.match(name);
        if (na.hasMatch()){
            if (na.captured(1).toInt() == num &&
                !QFileInfo::exists(QDir(fi.absoluteFilePath()).filePath(na.captured(2) + ".wft")) &&
                abraHasPictures(fi.absoluteFilePath()))
                pending << fi;
            continue;
        }
        if (abraHasPictures(fi.absoluteFilePath()))
            dates << fi;
    }
    QFileInfoList &list = pending.isEmpty() ? dates : pending;
    if (list.isEmpty())
        return QString();
    std::sort(list.begin(), list.end(), [&created](const QFileInfo &a, const QFileInfo &b){
        return created(a) < created(b);
    });
    return list.first().absoluteFilePath();
}

// The pictures of a direction may still be coming in when the one before it is done: wait
// until no file of the folder has changed for 30 s.  Escape stops the waiting (false).
bool MainWindow::abraWaitQuiet(const QString &dirPath)
{
    const qint64 quietMs = 30000;
    QLabel *progLabel = ui->toolBar->findChild<QLabel *>("abracadabraProgress");
    QAction *progAction = ui->toolBar->findChild<QAction *>("abracadabraProgressAction");
    bool shown = false;
    for (;;){
        QDateTime newest = QFileInfo(dirPath).lastModified();
        int count = 0;
        for (const QFileInfo &fi : QDir(dirPath).entryInfoList(QDir::Files)){
            ++count;
            if (fi.lastModified() > newest)
                newest = fi.lastModified();
        }
        const qint64 age = newest.msecsTo(QDateTime::currentDateTime());
        if (age >= quietMs || !QFileInfo(dirPath).isDir())
            break;
        const QString text = QString("Waiting for %1 (%2 files): pictures still coming in, %3 s")
                             .arg(QFileInfo(dirPath).fileName()).arg(count).arg((quietMs - age + 999) / 1000);
        if (progLabel)
            progLabel->setText(text);
        if (progAction)
            progAction->setVisible(true);
        shown = true;
        statusBar()->showMessage("Abracadabra: " + text);
        QElapsedTimer t;
        t.start();
        while (t.elapsed() < 500){
            QApplication::processEvents(QEventLoop::AllEvents, 50);
            if (EscapeCancel::requested())
                break;
            QThread::msleep(20);
        }
        if (EscapeCancel::requested())
            break;
    }
    if (shown && progAction)
        progAction->setVisible(false);
    return !EscapeCancel::requested();
}

void MainWindow::abracadabraRun()
{
    const QString title = "Abracadabra";
    m_abraLastDir.clear();          // set again when a direction is saved
    // green "OK" next to the button when everything went well, nothing otherwise
    QLabel *okLabel = ui->toolBar->findChild<QLabel *>("abracadabraOk");
    QAction *okAction = ui->toolBar->findChild<QAction *>("abracadabraOkAction");
    if (okAction)
        okAction->setVisible(false);
    auto showOk = [okLabel, okAction](const QString &text){
        if (okLabel)
            okLabel->setText(text);
        if (okAction)
            okAction->setVisible(true);
    };
    QSettings settings;
    // progress left of Directions; hidden again however Abracadabra ends
    QLabel *progLabel = ui->toolBar->findChild<QLabel *>("abracadabraProgress");
    QAction *progAction = ui->toolBar->findChild<QAction *>("abracadabraProgressAction");
    struct HideProgress { QAction *a; ~HideProgress(){ if (a) a->setVisible(false); } } hideProgress{progAction};
    QString progPrefix;        // "Direction 187-45°" or "Record 187"
    auto showProgress = [progLabel, progAction, &progPrefix](const QString &text){
        if (progLabel)
            progLabel->setText(progPrefix.isEmpty() ? text : progPrefix + "   " + text);
        if (progAction)
            progAction->setVisible(true);
        QApplication::processEvents();
    };

    QStringList todayKeys;     // today's date in the usual ways, digits only
    QDate today = QDate::currentDate();
    for (const char *fmt : {"yyyyMMdd", "ddMMyyyy", "MMddyyyy", "yyMMdd", "ddMMyy"})
        todayKeys << today.toString(fmt);
    QRegularExpression digitsOnly("^\\d+$");
    // a record taken in several directions: "<number>-<angle>" (186-0, 186-45 ... 186-315)
    QRegularExpression numberAngle("^(\\d+)-(\\d+)$");
    // "4-0-2", "4-0 (2)": a direction taken again by hand next to 4-0 - ignored (asked
    // 16.12.2026): not a date folder, not a direction, never renamed
    QRegularExpression retake("^\\d+-\\d+\\D");
    auto isIgramFolderName = [&](const QString &name){
        if (retake.match(name).hasMatch() || digitsOnly.match(name).hasMatch() || numberAngle.match(name).hasMatch())
            return true;
        QString digits = name;
        digits.remove(QRegularExpression("\\D"));
        for (const QString &k : todayKeys)
            if (digits.contains(k))
                return true;
        return false;
    };

    // images of a folder, in natural order (IMG_999 before IMG_1000); the picture of a record
    // (02.jpg next to 02.wft in the mirror folder) is not an interferogram - with it the
    // mirror folder was taken for a folder of interferograms
    auto listIgrams = [](const QString &dirPath){
        QStringList res;
        const QStringList ext = {"jpg", "jpeg", "png", "bmp", "tif", "tiff"};
        static const QRegularExpression digitsName("^\\d+$");
        const QDir dir(dirPath);
        const QFileInfoList files = dir.entryInfoList(QDir::Files);
        for (const QFileInfo &fi : files){
            if (digitsName.match(fi.completeBaseName()).hasMatch() &&
                QFileInfo::exists(dir.filePath(fi.completeBaseName() + ".wft")))
                continue;
            if (ext.contains(fi.suffix().toLower()) || RawImage::isRawFile(fi.absoluteFilePath()))
                res << fi.absoluteFilePath();
        }
        QCollator collator;
        collator.setNumericMode(true);
        collator.setCaseSensitivity(Qt::CaseInsensitive);
        std::sort(res.begin(), res.end(), [&collator](const QString &a, const QString &b){
            return collator.compare(QFileInfo(a).fileName(), QFileInfo(b).fileName()) < 0;
        });
        return res;
    };

    // 1. the folder just worked in: the folder of the interferogram the current wave front was made
    //    from, else the folder that was opened last (lastPath).  If interferograms lie directly in it,
    //    it IS the folder to process and the mirror folder is its parent (so a numbered folder such as
    //    "105" is no longer taken for the mirror folder's neighbour).  Otherwise it is the mirror folder
    //    and today's folder is looked for in it.
    QString startPath = !m_abraForced.isEmpty() ? m_abraForced : m_abraStart;
    if (startPath.isEmpty()){
        SurfaceManager *sm = m_surfaceManager;
        if (sm->m_currentNdx >= 0 && sm->m_currentNdx < sm->m_wavefronts.size()){
            wavefront *cw = sm->m_wavefronts[sm->m_currentNdx];
            if (cw->m_origin == WavefrontOrigin::Igram)
                startPath = cw->sourceFolder;
        }
    }
    if (startPath.isEmpty())
        startPath = settings.value("lastPath").toString();
    QString mirrorPath = QDir::cleanPath(startPath);
    QFileInfo dateDir;
    bool haveDate = false, dateIsToday = false;
    bool known = false;        // the folder with the interferograms was found directly
    bool inPlace = false;      // ... and it keeps its name (it is a number already)
    bool ownNumber = false;    // ... and its number is its name
    QString angleText;         // ... and it is one direction of a record ("186-45": "45")
    QFileInfo reworkDir;       // a direction folder that is taken again only if no newer folder is there
    // finishing a record: m_abraStart is the mirror folder itself
    const bool finishOnly = m_abraFinish >= 0 && m_abraForced.isEmpty();
    if (finishOnly){
        // nothing to look for
    }
    else if (!mirrorPath.isEmpty() && mirrorPath != "." && QDir(mirrorPath).exists() &&
        !retake.match(QFileInfo(mirrorPath).fileName()).hasMatch() && !listIgrams(mirrorPath).isEmpty()){
        dateDir = QFileInfo(mirrorPath);
        haveDate = known = true;
        ownNumber = digitsOnly.match(dateDir.fileName()).hasMatch();
        QRegularExpressionMatch na = numberAngle.match(dateDir.fileName());
        if (na.hasMatch())
            angleText = na.captured(2);
        inPlace = ownNumber || !angleText.isEmpty();   // a date folder (any date) gets the next number, as before
        QDir up(mirrorPath);
        if (up.cdUp())
            mirrorPath = up.absolutePath();
        // Directions on and the folder is a direction already taken ("168-0", renamed and
        // processed by hand): the next direction is the newer date folder next to it, if
        // there is one (looked for below); only without one is "168-0" worked again in place
        if (!angleText.isEmpty() && m_abraForced.isEmpty() && settings.value("abracadabra directions", false).toBool()){
            reworkDir = dateDir;
            known = inPlace = haveDate = false;
            angleText.clear();
        }
    }
    else if (!mirrorPath.isEmpty() && mirrorPath != "." && isIgramFolderName(QFileInfo(mirrorPath).fileName())){
        QDir up(mirrorPath);
        if (up.cdUp())
            mirrorPath = up.absolutePath();
    }
    QDir mirrorDir(mirrorPath);
    if (mirrorPath.isEmpty() || mirrorPath == "." || !mirrorDir.exists()){
        QMessageBox::warning(this, title, "There is no last opened folder. Open the mirror or an interferogram first.");
        return;
    }

    // wait until the surfaces are made and the surface tools are enabled again
    auto waitReady = [this](int ms){
        QElapsedTimer t;
        t.start();
        while (t.elapsed() < ms &&
               !(m_surfaceManager->m_surface_finished && m_surfTools->isEnabled())){
            QApplication::processEvents(QEventLoop::AllEvents, 50);
            QThread::msleep(10);
        }
    };

    // A direction is worked with the terms of "Enable All" (astigmatism, trefoil and up)
    // but without Z8, and so are the average of the directions and the record 0N; the
    // user's own enables come back when Abracadabra is done, also on an early return.
    struct EnablesBack {
        std::vector<bool> saved;
        SurfaceManager *sm;
        bool active;
        void restore(bool recompute){
            if (!active)
                return;
            active = false;
            zernEnables = saved;
            if (recompute)
                sm->computeZerns();
        }
        ~EnablesBack(){ restore(true); }
    };
    auto directionEnables = [](){
        for (size_t z = 0; z < zernEnables.size(); ++z)
            zernEnables[z] = (z == 4 || z == 5 || z >= 9);
    };

    // The directions of a record are 45 deg apart and may start at any angle (90, 135 ...
    // 0, 45), going on past 360.  The first one is the angle after the widest gap round the
    // circle (270, 315, 0, 90 -> 270; on a tie the smallest angle), the next one always
    // goes on after the last one, a gap is not filled (0, 45, 90, 180 -> 225; asked
    // 16.12.2026).  4 or 8 of them make the record.
    auto firstAngle = [](const QList<int> &done){
        QList<int> sorted = done;
        std::sort(sorted.begin(), sorted.end());
        sorted.erase(std::unique(sorted.begin(), sorted.end()), sorted.end());
        const int n = sorted.size();
        if (n == 0)
            return 0;
        int best = -1, widest = 0;
        for (int i = 0; i < n; ++i){
            int gap = (sorted[(i + 1) % n] - sorted[i] + 360) % 360;
            if (gap == 0)
                gap = 360;                  // one direction only
            if (gap >= widest){             // the last of equal gaps: it ends at the smallest angle
                widest = gap;
                best = i;
            }
        }
        return widest <= 45 ? sorted.first()                 // all 8 taken
                            : sorted[(best + 1) % n];
    };
    // stand removal over all directions of a record (their <angle>.wft), as the wizard does
    // it; the list keeps only the average with the stand removed and the map of the stand,
    // which is saved as AverageStandRemoved.wft.  nullptr when it failed (message shown).
    auto removeStand = [&](const QString &numberText, int &directions) -> wavefront * {
        QList<rotationDef *> rotations;
        const bool ccw = settings.value("stand astig ccw", true).toBool();
        for (int a = 0; a <= 315; a += 45){
            const QString f = mirrorDir.filePath(QString("%1-%2/%2.wft").arg(numberText).arg(a));
            if (QFile::exists(f))
                rotations << new rotationDef(f, ccw ? -a : a);
        }
        directions = rotations.size();
        define_input *page = new define_input(nullptr);
        page->showWork->setChecked(false);
        // 0N stand.pdf goes into the folder of the last direction by angle, counted from the
        // first one (4-315; 4-135 for 180 ... 135), not into the mirror folder (asked 16.12.2026)
        QList<int> angles;
        for (int a = 0; a <= 315; a += 45)
            if (QFile::exists(mirrorDir.filePath(QString("%1-%2/%2.wft").arg(numberText).arg(a))))
                angles << a;
        QString pdfDir = mirrorDir.absolutePath();
        if (!angles.isEmpty()){
            const int first = firstAngle(angles);
            int lastOffset = 0;
            for (int a : angles)
                lastOffset = qMax(lastOffset, (a - first + 360) % 360);
            pdfDir = mirrorDir.filePath(QString("%1-%2").arg(numberText).arg((first + lastOffset) % 360));
        }
        AstigReportPdfName = QDir(pdfDir).filePath("0" + numberText + " stand.pdf");
        progPrefix = QString("Record %1").arg(numberText);
        showProgress(QString("removing the stand (%1 directions)").arg(rotations.size()));
        const int beforeStand = m_surfaceManager->m_wavefronts.size();
        m_surfaceManager->m_askUnbalancedRotations = false;   // 4 directions 45 deg apart leave coma unbalanced; the PDF says so
        m_surfaceManager->m_standRemoved = nullptr;
        m_surfaceManager->computeStandAstig(page, rotations);
        m_surfaceManager->m_askUnbalancedRotations = true;
        delete page;
        qDeleteAll(rotations);
        // The average of the directions with the stand removed is m_standRemoved.  It is
        // NOT the last wave front: computeStandAstig() adds the map of the stand itself
        // ("Average Stand effects.") after it - 2.13 took that one and saved the stand
        // as AverageStandRemoved.wft and as the record 0N.
        wavefront *standRemoved = m_surfaceManager->m_standRemoved;
        if (m_surfaceManager->m_wavefronts.size() <= beforeStand || standRemoved == nullptr ||
            !m_surfaceManager->m_wavefronts.contains(standRemoved)){
            QMessageBox::warning(this, title, "The stand was not removed. Run Test Stand Astig Removal by hand.");
            return nullptr;
        }
        waitReady(60000);
        // the interferograms and the average of the last direction go
        {
            QList<int> drop;
            for (int i = m_surfaceManager->m_wavefronts.size() - 1; i >= 0; --i){
                wavefront *w = m_surfaceManager->m_wavefronts[i];
                if (w != standRemoved && w != m_surfaceManager->m_standAvg)
                    drop << i;
            }
            m_surfaceManager->deleteWaveFronts(drop);
            waitReady(30000);
        }
        m_surfTools->clickRow(m_surfaceManager->m_wavefronts.indexOf(standRemoved));
        m_surfaceManager->writeWavefront(mirrorDir.filePath("AverageStandRemoved.wft"), standRemoved, false);
        // the record is complete: the next Abracadabra works as usual again
        if (QCheckBox *dirs = ui->toolBar->findChild<QCheckBox *>("abracadabraDirections"))
            dirs->setChecked(false);          // its toggled() stores the setting
        return standRemoved;
    };

    // 7.-11. the record 0N.wft / .zrn in the mirror folder, the difference to the previous
    // record and the picture of the three.  A record of directions keeps in the list, next to
    // AverageStandRemoved and the stand, the previous record, this record (0N.wft read back)
    // and the difference (asked 16.12.2026).  problems: text that makes it a message box.
    auto saveRecord = [&](int number, wavefront *avg, bool direction, const QString &head,
                          const QString &problems, const QString &okText){
        const QString numberText = QString::number(number);
        const QString record = "0" + numberText;     // 0 + number of the folder; the name in the list stays "Average"
        // 7. wave front and Zernike file with the same number, in the mirror folder
        const QString wftPath = mirrorDir.filePath(record + ".wft");
        const QString zrnPath = mirrorDir.filePath(record + ".zrn");
        const QString picPath = mirrorDir.filePath(record + ".jpg");
        for (const QString &p : {wftPath, zrnPath, picPath}){
            // a record of directions replaces its 0N unasked (the stand is removed just now; a
            // single record of today taken as direction 0 left its own 0N there)
            if (QFile::exists(p) && !direction &&
                QMessageBox::question(this, title, QDir::toNativeSeparators(p) + " exists. Overwrite?") != QMessageBox::Yes)
                return;
        }
        m_surfaceManager->writeWavefront(wftPath, avg, false);
        bool zrnOk;
        {
            zernikeEditDlg zdlg(m_surfaceManager, this);
            zrnOk = zdlg.importCurrentAndSaveAs(zrnPath);
        }

        // 8. the record before this one: the highest number below ours
        QString prevPath;
        int prevNum = -1;
        QRegularExpression wftName("^(\\d+)\\.wft$", QRegularExpression::CaseInsensitiveOption);
        const QFileInfoList wfts = mirrorDir.entryInfoList(QStringList() << "*.wft", QDir::Files);
        for (const QFileInfo &fi : wfts){
            QRegularExpressionMatch m = wftName.match(fi.fileName());
            if (!m.hasMatch())
                continue;
            int v = m.captured(1).toInt();     // 04.wft is record 4, like folder 4
            if (v < number && v > prevNum){
                prevNum = v;
                prevPath = fi.absoluteFilePath();
            }
        }
        const QString report = head + QString("\nSaved %1%2")
                         .arg(QDir::toNativeSeparators(wftPath),
                              zrnOk ? ("\nand " + QDir::toNativeSeparators(zrnPath))
                                    : QString("\n(the Zernike file could not be saved)"));
        if (prevNum < 0){
            waitReady(30000);
            statusBar()->showMessage("Abracadabra: done (no previous record)");
            m_surfTools->clickRow(m_surfaceManager->m_wavefronts.indexOf(avg));
            if (!zrnOk || !problems.isEmpty())
                QMessageBox::warning(this, title, report + problems);
            else
                showOk(QString("OK  %1, no previous record").arg(record));
            return;
        }

        // 9. read the previous record and subtract it from the last one
        try {
            m_surfaceManager->loadWavefront(prevPath);
        } catch (int) {
            QMessageBox::warning(this, title, report + "\n\nCould not read " + QDir::toNativeSeparators(prevPath));
            return;
        }
        wavefront *prev = m_surfaceManager->m_wavefronts.back();
        waitReady(60000);
        // directions: this record is read back from 0N.wft and stays in the list as its own
        // wave front.  Otherwise, for the difference and the picture, the average carries the
        // new name (05.wft - 04.wft); in the list it stays "Average" and gets its old name back.
        wavefront *cur = avg;
        const QString avgOldName = avg->name;
        if (direction){
            try {
                m_surfaceManager->loadWavefront(wftPath);
                cur = m_surfaceManager->m_wavefronts.back();
                waitReady(60000);
            } catch (int) {
                cur = avg;
            }
        }
        if (cur == avg)
            avg->name = record + ".wft";
        m_surfaceManager->subtract(cur, prev, false);
        wavefront *diff = m_surfaceManager->m_wavefronts.back();
        waitReady(60000);

        // 10. mark the three, draw them in 3 columns and save the picture
        QList<int> three;
        three << m_surfaceManager->m_wavefronts.indexOf(prev)
              << m_surfaceManager->m_wavefronts.indexOf(cur)
              << m_surfaceManager->m_wavefronts.indexOf(diff);
        m_surfTools->selectIndices(three);
        QWidget *pic = m_surfaceManager->buildAllContours(three, 3);
        bool picOk = m_surfaceManager->m_allContours.save(picPath);
        delete pic;                                  // no window to close
        avg->name = avgOldName;

        // 11. mark and click Average in the list
        waitReady(30000);
        activateWindow();
        m_surfTools->clickRow(m_surfaceManager->m_wavefronts.indexOf(avg));
        statusBar()->showMessage("Abracadabra: done, " + QString::number(number) + " saved");
        if (!picOk || !zrnOk || !problems.isEmpty())
            QMessageBox::warning(this, title, report + (picOk ? QString() : "\n\nThe picture could not be saved.") + problems);
        else
            showOk(okText);
    };

    // finishing a record whose directions all have their <angle>.wft now (see below): only
    // the stand and the record 0N
    if (finishOnly){
        EnablesBack enablesBack{zernEnables, m_surfaceManager, true};
        directionEnables();
        const QString numberText = QString::number(m_abraFinish);
        int directions = 0;
        wavefront *avg = removeStand(numberText, directions);
        if (avg == nullptr || EscapeCancel::requested())
            return;
        saveRecord(m_abraFinish, avg, true,
                   QString("Record %1: the stand removed from %2 directions.").arg(numberText).arg(directions),
                   QString(), QString("OK  0%1: stand removed from %2 directions").arg(numberText).arg(directions));
        return;
    }

    // 2. numbered sub folders and today's folder
    int maxNum = -1;
    QMap<int, QList<int>> seriesAngles;   // records taken in directions: number -> angles done
    auto created = [](const QFileInfo &fi){
        return fi.birthTime().isValid() ? fi.birthTime() : fi.lastModified();
    };
    auto nextAngleOf = [&firstAngle](const QList<int> &done){
        if (done.isEmpty())
            return 0;
        const int first = firstAngle(done);
        int lastOffset = 0;
        for (int a : done)
            lastOffset = qMax(lastOffset, (a - first + 360) % 360);
        return (first + lastOffset + 45) % 360;
    };
    // the angles of record <num> as its folders on disk are now ("168-90" -> 90); with
    // processed only those with their <angle>.wft
    auto anglesOnDisk = [&](int num, bool processed){
        QList<int> res;
        for (const QFileInfo &fi : mirrorDir.entryInfoList(QDir::Dirs | QDir::NoDotAndDotDot)){
            QRegularExpressionMatch na = numberAngle.match(fi.fileName());
            if (!na.hasMatch() || na.captured(1).toInt() != num || res.contains(na.captured(2).toInt() % 360))
                continue;
            if (processed && !QFileInfo::exists(QDir(fi.absoluteFilePath()).filePath(na.captured(2) + ".wft")))
                continue;
            res << na.captured(2).toInt() % 360;
        }
        return res;
    };
    const QFileInfoList subdirs = mirrorDir.entryInfoList(QDir::Dirs | QDir::NoDotAndDotDot);
    for (const QFileInfo &fi : subdirs){
        if (retake.match(fi.fileName()).hasMatch())
            continue;
        if (digitsOnly.match(fi.fileName()).hasMatch()){
            maxNum = qMax(maxNum, fi.fileName().toInt());
            continue;
        }
        // "186-0" ... "186-315": number 186 is taken, and the folder is not a new one
        QRegularExpressionMatch na = numberAngle.match(fi.fileName());
        if (na.hasMatch()){
            maxNum = qMax(maxNum, na.captured(1).toInt());
            if (!seriesAngles[na.captured(1).toInt()].contains(na.captured(2).toInt() % 360))
                seriesAngles[na.captured(1).toInt()] << na.captured(2).toInt() % 360;
            continue;
        }
        if (known)
            continue;      // the folder is already chosen, only the numbers matter
        QString digits = fi.fileName();
        digits.remove(QRegularExpression("\\D"));
        bool isToday = false;
        for (const QString &k : todayKeys)
            if (digits.contains(k))
                isToday = true;
        // a folder named as today wins; otherwise the newest one
        bool better = !haveDate || (isToday && !dateIsToday) ||
                      (isToday == dateIsToday && created(fi) > created(dateDir));
        if (better){
            dateDir = fi;
            haveDate = true;
            dateIsToday = isToday;
        }
    }
    if (reworkDir.exists()){
        const bool newer = haveDate && (dateIsToday || created(dateDir) > created(reworkDir)) &&
                           !listIgrams(dateDir.absoluteFilePath()).isEmpty();
        if (!newer){       // no new direction taken: work the direction folder again, in place
            dateDir = reworkDir;
            haveDate = known = inPlace = true;
            angleText = numberAngle.match(reworkDir.fileName()).captured(2);
        }
    }
    // No new date folder next to the direction folders of the newest record (N-0 ... 4 or 8
    // of them) and the record has no 0N.wft yet: the record is finished, with Directions on
    // or off (asked 16.12.2026).  The directions with their <angle>.wft are taken as they
    // are, the others are processed, then the stand is removed and 0N saved.
    bool dateFolder = false;          // a folder with interferograms not named as a number
    for (const QFileInfo &fi : subdirs)
        if (!digitsOnly.match(fi.fileName()).hasMatch() && !numberAngle.match(fi.fileName()).hasMatch() &&
            !retake.match(fi.fileName()).hasMatch() && !listIgrams(fi.absoluteFilePath()).isEmpty()){
            dateFolder = true;
            break;
        }
    // The same for a record in one folder, renamed already ("12") but without its 012.wft:
    // with no new date folder it is processed in place, as if it had been opened (asked
    // 16.12.2026; before, from the mirror folder, "no folder with today's date").
    if (!m_abraBatch && !known && !dateFolder && maxNum >= 0 && !seriesAngles.contains(maxNum)){
        const QFileInfo single(mirrorDir.filePath(QString::number(maxNum)));
        if (single.isDir() && !QFileInfo::exists(mirrorDir.filePath("0" + QString::number(maxNum) + ".wft")) &&
            !listIgrams(single.absoluteFilePath()).isEmpty()){
            dateDir = single;
            haveDate = known = inPlace = ownNumber = true;
            angleText.clear();
            reworkDir = QFileInfo();
        }
    }
    if (!m_abraBatch && !seriesAngles.isEmpty() && seriesAngles.lastKey() == maxNum){
        const int sN = seriesAngles.lastKey();
        if (!dateFolder && !abraRecordDone(mirrorDir, sN)){
            const QList<int> &folders = seriesAngles[sN];
            QStringList have, todo, empty, pending;
            int a = firstAngle(folders);
            for (int k = 0; k < 8; ++k, a = (a + 45) % 360){
                if (!folders.contains(a))
                    continue;
                const QString name = QString("%1-%2").arg(sN).arg(a);
                const QString path = mirrorDir.filePath(name);
                if (QFileInfo::exists(QDir(path).filePath(QString::number(a) + ".wft")))
                    have << name;
                else if (QDir(path).exists() && !listIgrams(path).isEmpty()){
                    todo << name;
                    pending << path;
                }
                else
                    empty << name;
            }
            const QString where = QDir::toNativeSeparators(mirrorDir.absolutePath());
            // not 4 or 8 directions yet (a gap filled by hand, 4-135 next to 4-0 ... 4-180):
            // the directions not processed are, the record is finished later (8, or 4 asked)
            if (folders.size() != 4 && folders.size() != 8){
                if (!todo.isEmpty() &&
                    QMessageBox::question(this, title,
                        QString("Record %1 in\n%2\nhas %3 directions (%4).\n\nDirections to process: %5\n\nProcess them now?")
                            .arg(sN).arg(where).arg(folders.size()).arg((have + todo + empty).join(", "), todo.join(", "))) == QMessageBox::Yes)
                    m_abraQueue = pending;
                if (!todo.isEmpty())
                    return;
            }
            else {
                if (!empty.isEmpty()){
                    QMessageBox::warning(this, title, QString("Record %1: no interferograms and no <angle>.wft in\n%2")
                                         .arg(sN).arg(empty.join(", ")));
                    return;
                }
                const QString head = QString("Record %1 is not saved yet (0%1.wft) and there is no folder with today's date in\n%2\n\n"
                                             "Directions averaged already: %3\nDirections to process: %4\n\n")
                                     .arg(sN).arg(where, have.isEmpty() ? QString("none") : have.join(", "),
                                                  todo.isEmpty() ? QString("none") : todo.join(", "));
                // 4 directions: as after a direction, 4 more may follow (asked 16.12.2026)
                if (folders.size() == 4){
                    const int first = firstAngle(folders);
                    QStringList more;
                    for (int k = 0; k < 4; ++k)
                        more << QString::number((first + 180 + 45 * k) % 360);
                    const auto r = QMessageBox::question(this, title, head +
                        QString("Yes: %1remove the stand and save the record 0%2 now (4 directions).\n"
                                "No: %3 4 more directions follow (%4).\nCancel: nothing.")
                            .arg(todo.isEmpty() ? QString() : "process them, ", QString::number(sN),
                                 todo.isEmpty() ? QString("nothing to process now,") : QString("process them only,"),
                                 more.join(", ")),
                        QMessageBox::Yes | QMessageBox::No | QMessageBox::Cancel);
                    if (r == QMessageBox::Yes){
                        m_abraQueue = pending;
                        m_abraFinish = sN;
                        m_abraStart = mirrorDir.absolutePath();
                    }
                    else if (r == QMessageBox::No){
                        m_abraQueue = pending;
                        m_abraFinish = -2;         // the record goes on: its directions do not ask again
                    }
                    return;
                }
                if (QMessageBox::question(this, title, head +
                        QString("Process them, remove the stand and save the record 0%1 now?").arg(sN)) == QMessageBox::Yes){
                    m_abraQueue = pending;
                    m_abraFinish = sN;
                    m_abraStart = mirrorDir.absolutePath();
                }
                return;
            }
        }
    }
    // Directions on: direction folders of the open record taken but not processed yet (with
    // interferograms, without their <angle>.wft) are worked one by one, the new date folder last
    if (!m_abraBatch && !dateFolder && !seriesAngles.isEmpty() && settings.value("abracadabra directions", false).toBool()){
        const int sN = seriesAngles.lastKey();
        if (!abraRecordDone(mirrorDir, sN)){
            const QList<int> &folders = seriesAngles[sN];
            QStringList pending, names;
            QDateTime newest;
            int a = firstAngle(folders);
            for (int k = 0; k < 8; ++k, a = (a + 45) % 360){
                if (!folders.contains(a))
                    continue;
                const QString name = QString("%1-%2").arg(sN).arg(a);
                const QString path = mirrorDir.filePath(name);
                if (!QDir(path).exists() || QFileInfo::exists(QDir(path).filePath(QString::number(a) + ".wft")) ||
                    listIgrams(path).isEmpty())
                    continue;
                pending << path;
                names << name;
                if (!newest.isValid() || created(QFileInfo(path)) > newest)
                    newest = created(QFileInfo(path));
            }
            if (!pending.isEmpty()){
                const bool thenDate = haveDate && !digitsOnly.match(dateDir.fileName()).hasMatch() &&
                                      !numberAngle.match(dateDir.fileName()).hasMatch() &&
                                      (dateIsToday || created(dateDir) > newest) &&
                                      !listIgrams(dateDir.absoluteFilePath()).isEmpty();
                const QString q = QString("Record %1 has directions taken but not processed:\n%2%3\n\nProcess them now?")
                                  .arg(sN).arg(names.join(", "),
                                       thenDate ? "\nand then " + dateDir.fileName() + " as the next direction." : QString());
                if (QMessageBox::question(this, title, q) == QMessageBox::Yes){
                    m_abraQueue = pending;
                    m_abraThenDate = thenDate;
                    return;
                }
            }
        }
    }
    // Directions on and new date folders next to the record (asked 16.12.2026): the
    // directions of the open record not processed yet (N-angle without <angle>.wft, in
    // direction order) and then all date folders, in the order they were created, as the
    // next directions - after one question.  The date folders are renamed now and all are
    // worked one by one (the queue), so it does not matter which one the interferogram on
    // the screen is from.  A plain record folder ("4") stays a record of its own; only a
    // folder named "4-0" is direction 0.  One date folder and nothing pending: as before.
    if (!m_abraBatch && !inPlace && settings.value("abracadabra directions", false).toBool()){
        QFileInfoList dates;
        for (const QFileInfo &fi : subdirs)
            if (!digitsOnly.match(fi.fileName()).hasMatch() && !numberAngle.match(fi.fileName()).hasMatch() &&
                !retake.match(fi.fileName()).hasMatch() && !listIgrams(fi.absoluteFilePath()).isEmpty())
                dates << fi;
        std::sort(dates.begin(), dates.end(), [&created](const QFileInfo &a, const QFileInfo &b){
            return created(a) < created(b);
        });
        int series = -1;
        QList<int> done;
        if (!seriesAngles.isEmpty()){
            const int last = seriesAngles.lastKey();
            if (!abraRecordDone(mirrorDir, last) && seriesAngles[last].size() < 8){
                series = last;
                done = seriesAngles[last];
            }
        }
        QStringList pending, pendingNames;    // directions of the open record without <angle>.wft
        QStringList emptyNames;               // ... and without interferograms either
        if (series >= 0){
            int a = firstAngle(done);
            for (int k = 0; k < 8; ++k, a = (a + 45) % 360){
                if (!done.contains(a))
                    continue;
                const QString name = QString("%1-%2").arg(series).arg(a);
                const QString path = mirrorDir.filePath(name);
                if (!QFileInfo::exists(QDir(path).filePath(QString::number(a) + ".wft"))){
                    if (listIgrams(path).isEmpty())
                        emptyNames << name;
                    else {
                        pending << path;
                        pendingNames << name;
                    }
                }
            }
        }
        if (!dates.isEmpty() && (dates.size() > 1 || !pending.isEmpty() || (series >= 0 && done.size() >= 8))){
            if (series < 0){
                series = maxNum < 0 ? 0 : maxNum + 1;
                done.clear();
            }
            QStringList names, targets, lines;
            QList<int> taken = done;
            for (const QString &n : pendingNames)
                lines << n;
            for (const QFileInfo &fi : dates){
                if (taken.size() >= 8)
                    break;
                const int a = nextAngleOf(taken);
                taken << a;
                names << fi.fileName();
                targets << QString("%1-%2").arg(series).arg(a);
                lines << names.last() + "  ->  " + targets.last();
            }
            // 8 directions already: the record may be finished first (asked 16.12.2026) - its
            // directions not processed yet, then the stand and 0N; the date folder is left
            // for the next Abracadabra (a new record then)
            if (names.isEmpty()){
                if (!emptyNames.isEmpty()){
                    QMessageBox::warning(this, title, QString("Record %1 has 8 directions already, and no interferograms "
                                         "and no <angle>.wft in\n%2").arg(series).arg(emptyNames.join(", ")));
                    return;
                }
                const QString q = QString("Record %1 has 8 directions already and is not saved yet (0%1.wft).\n\n"
                                          "Yes: finish record %1 now - %2remove the stand and save 0%1. "
                                          "%3 is left for the next Abracadabra.\nNo: stop.")
                                  .arg(series)
                                  .arg(pendingNames.isEmpty() ? QString() : "process " + pendingNames.join(", ") + ", ",
                                       dates.first().fileName());
                if (QMessageBox::question(this, title, q) == QMessageBox::Yes){
                    m_abraQueue = pending;
                    m_abraFinish = series;
                    m_abraStart = mirrorDir.absolutePath();
                }
                return;
            }
            const QString q = QString("Directions of record %1, processed one by one in this order:\n\n%2%3\n\nGo on?")
                              .arg(series).arg(lines.join("\n"),
                                   dates.size() > names.size() ? QString("\n\n(the other date folders are left)") : QString());
            if (QMessageBox::question(this, title, q) != QMessageBox::Yes)
                return;
            // wave fronts already made from a folder go with it (they are not made again)
            auto moveSources = [this, &mirrorDir](const QString &from, const QString &to){
                const QString f = QDir::cleanPath(mirrorDir.filePath(from));
                for (wavefront *w : m_surfaceManager->m_wavefronts)
                    if (!w->sourceFolder.isEmpty() && QDir::cleanPath(w->sourceFolder).compare(f, Qt::CaseInsensitive) == 0)
                        w->sourceFolder = mirrorDir.filePath(to);
            };
            QStringList queue = pending;
            for (int i = 0; i < names.size(); ++i){
                if (!mirrorDir.rename(names[i], targets[i])){
                    QMessageBox::warning(this, title, QString("Could not rename \"%1\" to \"%2\". Is the folder open in another program?")
                                         .arg(names[i], targets[i]) +
                                         (i == 0 ? QString() : "\n\nRenamed already: " + targets.mid(0, i).join(", ")));
                    return;
                }
                moveSources(names[i], targets[i]);
                queue << mirrorDir.filePath(targets[i]);
            }
            m_abraQueue = queue;
            m_abraThenDate = false;
            return;
        }
    }
    if (!haveDate){
        QMessageBox::warning(this, title, "There is no folder with today's date in\n" +
                             QDir::toNativeSeparators(mirrorPath));
        return;
    }
    // "Directions" next to the button: today's folder becomes the next direction of the open
    // record (the newest N-angle series without its 0N.wft yet and with fewer than 8
    // directions), else direction 0 of a new one.  The series goes on 45 deg after its
    // first direction, past 360 (started at 90: 90 ... 315, 0, 45).
    if (!inPlace && settings.value("abracadabra directions", false).toBool()){
        int series = -1, nextAngle = 0;
        if (!seriesAngles.isEmpty()){
            const int last = seriesAngles.lastKey();
            const QList<int> &done = seriesAngles[last];
            if (!abraRecordDone(mirrorDir, last) && done.size() < 8){
                series = last;
                nextAngle = nextAngleOf(done);
            }
        }
        // a direction processed by hand must have its "<angle>.wft" in its folder, or the
        // stand removal at the end goes without it
        if (series >= 0){
            QStringList missing;
            for (int a : seriesAngles[series])
                if (!QFileInfo::exists(mirrorDir.filePath(QString("%1-%2/%2.wft").arg(series).arg(a))))
                    missing << QString("%1-%2\\%2.wft").arg(series).arg(a);
            if (!missing.isEmpty() &&
                QMessageBox::question(this, title, "Not found in\n" + QDir::toNativeSeparators(mirrorPath) +
                    ":\n" + missing.join("\n") + "\n\nWithout it that direction is left out of the stand removal.\n"
                    "Go on with direction " + QString::number(nextAngle) + QChar(0x00B0) + " anyway?") != QMessageBox::Yes)
                return;
        }
        if (series < 0)
            series = maxNum < 0 ? 0 : maxNum + 1;
        angleText = QString::number(nextAngle);
        ownNumber = false;
        maxNum = series - 1;          // so that the number below is the series
    }
    const bool direction = !angleText.isEmpty();
    const int number = ownNumber ? dateDir.fileName().toInt()
                     : (direction && inPlace) ? numberAngle.match(dateDir.fileName()).captured(1).toInt()
                     : (maxNum < 0 ? 0 : maxNum + 1);
    const QString numberText = QString::number(number);
    // the name the folder ends up with: "187", or "187-45" for a direction
    const QString folderName = (direction && !inPlace) ? numberText + "-" + angleText : numberText;
    progPrefix = direction ? QString("Direction %1-%2").arg(numberText, angleText) + QChar(0x00B0) : QString("Record %1").arg(numberText);
    if (listIgrams(dateDir.absoluteFilePath()).isEmpty()){
        QMessageBox::warning(this, title, "There are no interferograms in\n" +
                             QDir::toNativeSeparators(dateDir.absoluteFilePath()));
        return;
    }
    // a record of this number is already there (the folder keeps its number): do not overwrite it unasked
    if (ownNumber && QFileInfo::exists(mirrorDir.filePath("0" + numberText + ".wft")) &&
        QMessageBox::question(this, title,
            QString("The record 0%1.wft already exists in\n%2\n\nReplace it?").arg(numberText,
                QDir::toNativeSeparators(mirrorDir.absolutePath()))) != QMessageBox::Yes)
        return;

    // 3. rename (not when the folder already has its number or is not named as a date)
    if (!inPlace && !mirrorDir.rename(dateDir.fileName(), folderName)){
        QMessageBox::warning(this, title, QString("Could not rename \"%1\" to \"%2\". Is the folder open in another program?")
                             .arg(dateDir.fileName(), folderName));
        return;
    }
    const QString igramDir = inPlace ? dateDir.absoluteFilePath() : mirrorDir.filePath(folderName);
    const QStringList igrams = listIgrams(igramDir);

    // a direction: "Enable All" without Z8 (EnablesBack above)
    EnablesBack enablesBack{zernEnables, m_surfaceManager, false};
    if (direction){
        enablesBack.active = true;
        directionEnables();
    }

    // 4. all interferograms, with the current DFTFringe settings (the way the batch does it)
    QList<wavefront *> made;
    QStringList skipped;
    int n = 0, reused = 0;
    const QString oldFolder = dateDir.absoluteFilePath();   // where they were before the rename
    auto sameFolder = [](const QString &a, const QString &b){
        return !a.isEmpty() && QDir::cleanPath(a).compare(QDir::cleanPath(b), Qt::CaseInsensitive) == 0;
    };
    for (const QString &fn : igrams){
        if (EscapeCancel::requested())
            break;                      // Escape: the message comes from the button (Busy)
        showProgress(QString("%1 / %2 interferograms").arg(n + 1).arg(igrams.size()));
        // already processed (loaded in the program from this very interferogram): do not make it again
        wavefront *existing = nullptr;
        for (wavefront *w : m_surfaceManager->m_wavefronts)
            if (w->m_origin == WavefrontOrigin::Igram && w->name == QFileInfo(fn).baseName() &&
                (sameFolder(w->sourceFolder, oldFolder) || sameFolder(w->sourceFolder, igramDir))){
                existing = w;
                break;
            }
        if (existing){
            existing->sourceFolder = igramDir;
            made << existing;
            ++reused;
            ++n;
            continue;
        }
        statusBar()->showMessage(QString("Abracadabra: %1 / %2  %3")
                                 .arg(++n).arg(igrams.size()).arg(QFileInfo(fn).fileName()));
        QApplication::processEvents();
        ui->SelectOutSideOutline->setChecked(true);
        if (!m_igramArea->openImage(fn)){
            skipped << QFileInfo(fn).fileName() + " (cannot be read)";
            continue;
        }
        QApplication::processEvents();
        if (m_igramArea->m_outside.m_radius == 0){
            skipped << QFileInfo(fn).fileName() + " (no outline)";
            continue;
        }
        m_igramArea->nextStep();
        QApplication::processEvents();
        ui->tabWidget->setCurrentIndex(2);
        m_dftTools->wasPressed = true;
        m_dftArea->success = false;
        m_dftArea->makeSurface();
        QApplication::processEvents();
        if (!m_dftArea->success || m_surfaceManager->m_wavefronts.isEmpty()){
            skipped << QFileInfo(fn).fileName() + " (failed)";
            continue;
        }
        made << m_surfaceManager->m_wavefronts.back();
    }
    waitReady(60000);
    if (EscapeCancel::requested())
        return;
    // in the order they were made in (reused ones are older), as Accuracy expects
    std::sort(made.begin(), made.end(), [this](wavefront *a, wavefront *b){
        return m_surfaceManager->m_wavefronts.indexOf(a) < m_surfaceManager->m_wavefronts.indexOf(b);
    });
    QString skippedText = skipped.isEmpty() ? QString()
                          : "\n\nSkipped:\n" + skipped.join("\n");
    if (made.size() < 4){
        QMessageBox::warning(this, title, QString("Only %1 wave fronts were made, Accuracy needs at least four. "
                             "The folder is already renamed to \"%2\".").arg(made.size()).arg(numberText) + skippedText);
        return;
    }

    // 5. Accuracy until no red point is left
    showProgress(QString("%1 / %1 interferograms, Accuracy").arg(igrams.size()));
    int removed = 0;
    QString err;
    if (!m_surfaceManager->cleanByAccuracy(made, removed, err)){
        if (EscapeCancel::requested())
            return;
        QMessageBox::warning(this, title, "Accuracy stopped: " + err + skippedText);
        return;
    }
    // the last Accuracy (no red points) as Accuracy.pdf in the folder of the interferograms
    const QString accPdf = m_surfaceManager->writeAccuracyPdf(made, igramDir);
    if (EscapeCancel::requested())
        return;

    // 6. mark the rest and average them
    QList<int> idx;
    for (wavefront *wf : made)
        idx << m_surfaceManager->m_wavefronts.indexOf(wf);
    m_surfTools->selectIndices(idx);
    showProgress(QString("%1 / %1 interferograms, average").arg(igrams.size()));
    const int before = m_surfaceManager->m_wavefronts.size();
    m_surfaceManager->average(made);
    if (m_surfaceManager->m_wavefronts.size() <= before){   // cancelled in the dialog of the average
        QMessageBox::warning(this, title, "The average was not made (cancelled). The folder is already renamed to \"" +
                             numberText + "\"." + skippedText);
        return;
    }
    waitReady(60000);
    if (EscapeCancel::requested())
        return;
    wavefront *avg = m_surfaceManager->m_wavefronts.back();

    // one direction of a record ("186-45"): the wave front goes into its own folder as
    // "45.wft", next to Accuracy.pdf; no Zernike file, no difference to the previous record
    // (that is for the whole record, after the stand removal)
    if (direction){
        const QString dirWft = QDir(igramDir).filePath(angleText + ".wft");
        if (QFile::exists(dirWft) &&
            QMessageBox::question(this, title, QDir::toNativeSeparators(dirWft) + " exists. Overwrite?") != QMessageBox::Yes)
            return;
        m_surfaceManager->writeWavefront(dirWft, avg, false);
        m_abraLastDir = igramDir;     // the wrapper looks for the next direction after it
        waitReady(30000);
        activateWindow();
        m_surfTools->clickRow(m_surfaceManager->m_wavefronts.indexOf(avg));
        statusBar()->showMessage("Abracadabra: done, " + QDir::toNativeSeparators(dirWft) + " saved");
        const QString dirName = QFileInfo(igramDir).fileName();
        if (accPdf.isEmpty() || !skipped.isEmpty())
            QMessageBox::warning(this, title, QString("%1 interferograms, %2 far out removed, %3 averaged.\nSaved %4")
                                 .arg(igrams.size() - skipped.size()).arg(removed).arg(made.size())
                                 .arg(QDir::toNativeSeparators(dirWft)) +
                                 (accPdf.isEmpty() ? QString("\n\nAccuracy.pdf could not be saved.") : QString()) + skippedText);
        else
            showOk(QString("OK  %1/%2.wft: %3 averaged, %4 removed").arg(dirName, angleText)
                   .arg(made.size()).arg(removed) +
                   (reused ? QString(", %1 already processed").arg(reused) : QString()));
        // finishing a record: the stand and 0N come after its last direction (the wrapper);
        // -2: it was answered already that 4 more directions follow
        if (m_abraFinish != -1)
            return;

        // the last direction: 8 directions end the record; after 4 ask whether 4 more follow
        // (not when the 5th is there already).  The series may start at any angle.
        const QList<int> folders = anglesOnDisk(number, false);
        const QList<int> done = anglesOnDisk(number, true);
        const int first = firstAngle(folders);
        bool last = (done.size() >= 8);
        if (done.size() == 4 && !folders.contains((first + 180) % 360)){
            QStringList four, more;
            for (int k = 0; k < 4; ++k){
                four << QString::number((first + 45 * k) % 360);
                more << QString::number((first + 180 + 45 * k) % 360);
            }
            last = QMessageBox::question(this, title,
                       QString("Directions %1 of record %2 are done.\n\n"
                               "Yes: remove the stand and save the record 0%2 now (4 directions).\n"
                               "No: 4 more directions follow (%3).")
                           .arg(four.join(", "), numberText, more.join(", "))) == QMessageBox::Yes;
        }
        if (!last || EscapeCancel::requested())
            return;

        // stand removal over all directions of this record, as the wizard does it;
        // the average of the directions and the record 0N keep "Enable All" without Z8,
        // the user's own enables come back at the very end
        int directions = 0;
        avg = removeStand(numberText, directions);
        if (avg == nullptr || EscapeCancel::requested())
            return;
        // ... and on to the record 0N.wft / .zrn / .jpg below
    }

    saveRecord(number, avg, direction,
               QString("%1 interferograms, %2 far out removed, %3 averaged.")
                   .arg(igrams.size() - skipped.size()).arg(removed).arg(made.size()),
               (accPdf.isEmpty() ? QString("\n\nAccuracy.pdf could not be saved.") : QString()) + skippedText,
               QString("OK  0%1: %2 averaged, %3 removed").arg(numberText).arg(made.size()).arg(removed) +
                   (reused ? QString(", %1 already processed").arg(reused) : QString()));
}

void MainWindow::on_actionCamera_Calibration_triggered()
{
    if(m_cameraCalibWizard == nullptr){
        spdlog::get("logger")->trace("new cameraCalibWizard");
        m_cameraCalibWizard = new cameraCalibWizard;
        m_cameraCalibWizard->setAttribute( Qt::WA_DeleteOnClose, true );
        m_cameraCalibWizard->show();
    }
    else{
        // bring to front the already oppened window
        m_cameraCalibWizard->activateWindow();
        m_cameraCalibWizard->raise();
    }
}
#include "unwraperrorsview.h"
void MainWindow::on_actionShow_unwrap_errors_triggered()
{
    m_surfaceManager->showUnwrap();
}



void MainWindow::on_actionastig_Stats_triggered()
{
    if (m_astigStatsDlg)
        delete m_astigStatsDlg;
    m_astigStatsDlg = new astigStatsDlg(m_surfaceManager->m_wavefronts, this);
    m_astigStatsDlg->show();
}

void MainWindow::on_actionSave_Zernike_Values_in_CSV_triggered()
{
    QSettings set;
    QString path = set.value("lastPath",".").toString();
    QFile fn(path);

    QString fName = QFileDialog::getSaveFileName(0,
        tr("Save Zernike values"), path + "//Zerns.csv",0,0,QFileDialog::DontConfirmOverwrite);


    if (fName.isEmpty())
        return;
    QFile f(fName);
    QTextStream out(&f);
    if (f.open(QIODevice::WriteOnly | QIODevice::Append)) {

        for (int z = 0; z < Z_TERMS; ++z){
            out << "," <<zernsNames[z];
        }

        QStringList dirs = path.split("/");
        out << Qt::endl << Qt::endl;
        for (int i = 0; i < m_surfaceManager->m_wavefronts.size(); ++i){
            wavefront* wf = m_surfaceManager->m_wavefronts[i];
            QStringList paths = wf->name.split('/');
            if (paths.size() > 1)
                out << paths[paths.size()-2] + "/" + paths.last();
            else{
                out <<  dirs.back() + "/" + wf->name;
            }
            for (int z = 0; z < Z_TERMS; ++z){
                out << "," << wf->InputZerns[z];
            }
            out << Qt::endl;
        }
    }
}

void MainWindow::on_actionAverage_wave_front_files_triggered()
{
    QStringList files = SelectWaveFrontFiles();
    if (files.size() == 0)
        return;
    m_surfaceManager->averageWavefrontFiles( files);
}
#include <qwt_plot_curve.h>


void MainWindow::on_polygonRb_clicked(bool checked)
{
    m_igramArea->PolyAreaActive(checked);
    m_regionsEdit->show();
}

void MainWindow::on_autoOutline_clicked()
{
    m_igramArea->autoTraceOutline();
}

void MainWindow::on_autoChannel_clicked(bool checked)
{
    if (!checked)
        return;
    colorChannel::get_instance()->setAuto(checked);
    QSettings set;
    set.setValue("colorChannelUseAuto", checked);
    set.setValue("colorChannelUseRed", !checked);
    set.setValue("colorChannelUseGreen", !checked);
    set.setValue("colorChannelUseBlue", !checked);

}

void MainWindow::on_redChannel_clicked(bool checked)
{
    colorChannel::get_instance()->setRed(checked);
    QSettings set;
    set.setValue("colorChannelUseRed", checked);
    set.setValue("colorChannelUseGreen", !checked);
    set.setValue("colorChannelUseBlue", !checked);
    set.setValue("colorChannelUseAuto", !checked);
}

void MainWindow::on_greenChannel_clicked(bool checked)
{
    colorChannel::get_instance()->setGreen(checked);
    QSettings set;
    set.setValue("colorChannelUseGreen", checked);
    set.setValue("colorChannelUseBlue", !checked);
    set.setValue("colorChannelUseRed", !checked);
    set.setValue("colorChannelUseAuto", !checked);
}

void MainWindow::on_blueChannel_clicked(bool checked)
{
    colorChannel::get_instance()->setBlue(checked);
    QSettings set;
    set.setValue("colorChannelUseBlue", checked);
    set.setValue("colorChannelUseGreen", !checked);
    set.setValue("colorChannelUseRed", !checked);
    set.setValue("colorChannelUseAuto", !checked);
}

void MainWindow::on_showColorIgram_clicked(bool checked)
{
    colorChannel::get_instance()->showOriginalColorImage(checked);
    QSettings set;
    set.setValue("colorChannelShowColor", checked);
}

void MainWindow::on_useLastOutline_clicked()
{
    if (!m_igramArea->igramGray.isNull())
        m_igramArea->useLastOutline();
}

void MainWindow::on_actionCreate_Movie_of_wavefronts_triggered()
{
    if (QMessageBox::No == QMessageBox::question(0,"---------- 3D  wave front Video maker -------------","This will create an 3D image of each wave front file selected and save it as an image.\n"
                                                 " So a video app can turn them into a movie. Select Yes if you want to continue."))
    {
       return;
    }
    QStringList fileNames = SelectWaveFrontFiles();
    this->setCursor(Qt::WaitCursor);
    QProgressDialog pd("    Loading wavefronts in PRogress.", "Cancel", 0, 100);
    EscapeCancel::Busy escBusy;
    pd.setRange(0, fileNames.size());
    if (fileNames.length()> 0)
        pd.show();

    //ask which sets to make (asig and/or wavefronts)
    bool dowavefront = false;
    bool doastig = false;
    astigScatterPlot *astigPlot = NULL;
    QWidget *astigWindow = NULL;
    QString waveprefix("f");
    QString astigprefix("astig");
    if (QMessageBox::Yes == QMessageBox::question(0,"3D","Make image of 3D model of each wave front?"))
    {
       dowavefront = true;
       bool ok{};
           QString text = QInputDialog::getText(this, tr("QInputDialog::getText()"),
                                                tr("File prefix"), QLineEdit::Normal,
                                                waveprefix, &ok);
           if (ok && !text.isEmpty())
               waveprefix = text;
    }
    if (!dowavefront) {
        if (QMessageBox::Yes == QMessageBox::question(0,"astig","Make plot of astig for each wave front?"))
        {
            doastig = true;
            bool ok{};
            QString text = QInputDialog::getText(this, tr("QInputDialog::getText()"),
                                                 tr("file prefix"), QLineEdit::Normal,
                                                 astigprefix, &ok);
            if (ok && !text.isEmpty())
                astigprefix = text;
            astigPlot = new astigScatterPlot;
            QVBoxLayout *layout = new QVBoxLayout();
            astigWindow = new QWidget();
            layout->addWidget(astigPlot);
            astigWindow->setLayout(layout);
            astigWindow->resize(1000,1000);
            astigWindow->show();

        }
    }
    if (!doastig and !dowavefront)
        return;
    int cnt = 0;
    QSettings set;
    QString lastPath = set.value("lastPath",".").toString();
    //int memThreshold = set.value("lowMemoryThreshold",300).toInt();
    QImage img = m_ogl->m_surface->render(1000,1000);

    int width = img.width();
    int height = img.height();

    try {

        QString dir = QFileDialog::getExistingDirectory(0, "Select directory where images will be saved.", lastPath,
                                                        QFileDialog::ShowDirsOnly
                                                        | QFileDialog::DontResolveSymlinks);
        int framecnt = 0;
        int astigCnt = 0;
        if (dir.length() > 0){


            foreach (QString name, fileNames){

                QApplication::processEvents();

                if (pd.wasCanceled() || EscapeCancel::requested())
                    break;


                pd.setLabelText(name);
                QApplication::processEvents();
                wavefront *wf = m_surfaceManager->readWaveFront(name);

                m_surfaceManager->makeMask(wf);
                m_surfaceManager->generateSurfacefromWavefront(wf);
                m_surfaceManager->computeMetrics(wf);

                pd.setValue(++cnt);

                m_ogl->m_surface->setSurface(wf);
                QPointF astig(wf->InputZerns[4], wf->InputZerns[5]);
                delete wf;
                QApplication::processEvents();
                if (dowavefront){
                    QImage img = m_ogl->m_surface->render(1000,1000);
                    QPainter painter(&img);
                    painter.setPen(Qt::yellow);
                    painter.setBrush(Qt::yellow);
                    QFileInfo info(name);
                    painter.drawText(20,50, info.baseName());
                    cv::Mat frame = cv::Mat(img.height(), img.width(),CV_8UC4, img.bits(), img.bytesPerLine()).clone();
                    cv::Mat resized;
                    cv::resize(frame, resized, cv::Size(width,height));
                    // write frame
                    QString filename = dir + "//" + QString("%1%2.jpg").arg(waveprefix).arg(framecnt++,3,10, QChar('0'));
                    img.save ( filename );
                }
                if (doastig){

                    astigPlot->addValue("", astig);

                    // write frame
                    QString filename = dir + "//" + QString("%1%2.jpg").arg(astigprefix).arg(astigCnt++,3,10, QChar('0'));
                    astigWindow->grab().save ( filename );

                }
            }
        }
        if (QMessageBox::Yes == QMessageBox::question(0,"---------- 3D  wave front Video maker -------------","Do you have FFMpeg and want it to make a video from these images?"))

        {
            QString cmd = QString("ffmpeg -framerate 1 -i %1%03d.jpg -c:v libx264 -vf format=yuv420p -y -r 25 %2")
                .arg(dowavefront ? waveprefix : astigprefix,
                    dowavefront ? "waveFronts.mp4" : "astig.mp4");

            bool ok = false;
            QString text = QInputDialog::getText(this,
            "------------------ FFmpeg command to create video from images.----------------",
            "--------------------  Command to make 2 fps.  Copy to command line app.  -----------------",
             QLineEdit::Normal,
             QString(cmd) ,&ok);
            if (ok) {
                QDialog *dialog = new QDialog;
                dialog->setWindowTitle("ffmpeg output");
                dialog->resize(1000,1000);
                QTextEdit *textEdit = new QTextEdit(dialog);

                QPushButton *closeButton = new QPushButton("Close", dialog);

                QVBoxLayout *layout = new QVBoxLayout(dialog);
                layout->addWidget(textEdit);
                layout->addWidget(closeButton);

                dialog->setLayout(layout);

                QObject::connect(closeButton, &QPushButton::clicked, dialog, &QDialog::close);

                dialog->show();

                cmd = textEdit->toPlainText();
                qDebug() << "plain text"<< text;
                QApplication::setOverrideCursor(Qt::WaitCursor);
                QProcess *proc = new QProcess;

#if QT_VERSION >= QT_VERSION_CHECK(6, 0, 0)
                QObject::connect(proc, &QProcess::finished, proc, &QObject::deleteLater);
                connect(proc, &QProcess::finished, [=](int exitCode, QProcess::ExitStatus exitStatus){ qDebug() << "what" << exitStatus << "code" << exitCode; });
#else
                //QProcess::finished is overloaded in Qt5
                QObject::connect(proc, QOverload<int, QProcess::ExitStatus>::of(&QProcess::finished), proc, &QObject::deleteLater);
                connect(proc, QOverload<int, QProcess::ExitStatus>::of(&QProcess::finished),
                    [=](int exitCode, QProcess::ExitStatus exitStatus){ qDebug() << "what" << exitStatus << "code" << exitCode; });
#endif


                // ensure we kill ffmpeg if the dialog is closed
                connect(dialog, &QDialog::finished, dialog, [=](int) {
                    if (proc->state() == QProcess::Running) {
                        proc->kill();
                        proc->waitForFinished();
                        qDebug() << "ffmpeg Process killed by user";
                    }
                });

                proc->setProcessChannelMode(QProcess::MergedChannels);
                proc->setWorkingDirectory(dir);
                QStringList args = QProcess::splitCommand(text);
                qDebug() << "args" << args.mid(1);
                proc->start("ffmpeg",args.mid(1));


                connect(proc, &QProcess::readyRead, textEdit, [proc, textEdit]() {
                    QString output = proc->readAll();
                    if (!output.isEmpty())
                        textEdit->append(output);
                });

                QEventLoop loop;
#if QT_VERSION >= QT_VERSION_CHECK(6, 0, 0)
                QObject::connect(proc, &QProcess::finished, &loop, &QEventLoop::quit);
#else
                //QProcess::finished is overloaded in Qt5
                QObject::connect(proc, QOverload<int, QProcess::ExitStatus>::of(&QProcess::finished), &loop, &QEventLoop::quit);
#endif
                loop.exec();

                qDebug() << "done" ;


                QApplication::restoreOverrideCursor();

                QString fn = dir + "/" + args.last();
                QDesktopServices::openUrl(fn);
            }
        }

    }
    catch(std::exception& e) {

        qWarning() <<  "Exception writing video " << e.what();
    }
    if (astigWindow != NULL)
        delete astigWindow;
    this->setCursor(Qt::ArrowCursor);
    QApplication::restoreOverrideCursor();
}

void MainWindow::on_actionDebugStuff_triggered()
{
    zernikeProcess *zp = zernikeProcess::get_Instance();
    wavefront *wf = m_surfaceManager->m_wavefronts[m_surfaceManager->m_currentNdx];


    // compute annular defocus from circular value
    double obs = 0.5;
    double e = sqrt(1 + obs * obs);

    double a4 = 1./ (1 - obs * obs) * (+ wf->InputZerns[3] - (std::sqrt(3)*obs*obs * wf->InputZerns[0] ));
    qDebug() << "defocus circular" << wf->InputZerns[3] << "annular" << a4;
    std::vector<double> rho = {1., 0., 1.};
    std::vector<double> theta;

    theta.push_back(M_PI);
    theta.push_back(0.);
    theta.push_back(0);

    arma::rowvec r(rho);
    arma::rowvec t(theta);

   arma::Mat<double> rhoTheta = arma::join_cols(r,t);
    int max =4;

    qDebug() << "e" << e;
   arma::mat zerns = zapm(r.as_col(), t.as_col(), obs, max);

   dumpArma(zerns, "Y = 0 obs = .5  ", {"   X   ","piston","xTilt","yTilt", "defocus", "xastig", "yastig"},{"x = -1", "x = 0","x = 1"});
   qDebug() << "dump done";


  std::vector<double> zs =  zp->ZernFitWavefront(*wf);
   for (int i = 0; i < 10; ++i){
       qDebug() << "z " << i << zs[i] << wf->InputZerns[i];

   }
   return;

}


#include "outlinestatsdlg.h"
void MainWindow::on_actionShow_outline_statistics_triggered()
{
    QSettings settings;
    QString lastPath = settings.value("lastPath",".").toString();

    QFileDialog dialog(this);
    dialog.setDirectory(lastPath);
    dialog.setFileMode(QFileDialog::ExistingFiles);
    dialog.setNameFilter(tr("oln (*.oln)"));

    if (dialog.exec()) {
        QStringList fileNames = dialog.selectedFiles();
        outlineStatsDlg outDlg(fileNames, this);
        outDlg.exec();
        QFileInfo info(fileNames[0]);
        lastPath = info.absolutePath();
        settings.setValue("lastPath",lastPath);
    }
}

void MainWindow::on_actionPlay_batch_results_review_movie_triggered()
{
    QDesktopServices::openUrl(QUrl(batchIgramWizard::reviewFileName));
}

void MainWindow::on_useExistingAsGuide_clicked(bool checked)
{
    QSettings set;
    set.setValue("useGuideOutline", checked);
}

void MainWindow::on_autoTraceCB_clicked(bool checked)
{
    QSettings set;
    set.setValue("autoOutline", checked);
}

void MainWindow::on_scanMargin_valueChanged(int arg1)
{
    QSettings set;
    set.setValue("outlineScanRange", arg1);
}

void MainWindow::on_autoOutlineHelp_clicked()
{
    QString link = qApp->applicationDirPath() + "/res/Help/outlineing.html";
    QDesktopServices::openUrl(QUrl(link));
}
void MainWindow::on_actionwave_front_transforms_triggered()
{
   m_surfaceManager->transform();

}

void MainWindow::on_actiontilt_versus_astig_analysis_triggered()
{

    m_surfaceManager->tiltAnalysis();
}

void MainWindow::on_actionSave_curent_profile_triggered()
{
    if (m_profilePlot->m_wf == 0)
        return;
    QSettings settings;
    QString lastPath = settings.value("projectPath",".").toString();
    QString fName = QFileDialog::getSaveFileName(0,
        tr("Save Profile"), lastPath + "//profile.txt");
    if (fName.isEmpty())
        return;
    QFile f(fName);
    QTextStream out(&f);
    if (f.open(QIODevice::WriteOnly )){
            QPolygonF points = m_profilePlot->createProfile(m_profilePlot->m_showNm * m_profilePlot->m_showSurface,m_profilePlot->m_wf);
            foreach (QPointF pt, points) {
                out << pt.x() << " " << pt.y() << Qt::endl;
            }
    }
}

void MainWindow::on_actionProcess_PSI_interferograms_triggered()
{
   m_dftArea->doPSIstep1();

}

#include "zernikesmoothingdlg.h"
void MainWindow::on_actionSmooth_current_wave_front_triggered()
{

    SurfaceManager &sm = *SurfaceManager::get_instance();
    if (sm.m_wavefronts.size() == 0){
        QMessageBox::warning(this, "No Wavefronts", "You must first load a wave front");
        return;
    }
    ZernikeSmoothingDlg *dlg = new ZernikeSmoothingDlg(*sm.m_wavefronts[sm.m_currentNdx], this);
    dlg->setAttribute(Qt::WA_DeleteOnClose);
    dlg->resize(1000,1000);
    dlg->show();
    return;
}

void MainWindow::on_useAnnulust_clicked()
{
    m_igramArea->useAnnulusforCenterOutine();
}




void MainWindow::on_actionHot_Keys_triggered()
{
    QString msgtext =
            QString("<html><body><h3><u>hot keys (interferogram or results tab</u>> </h3>")+
            "<dl>"
            "<dt><b>I, ctrl-o</b></dt>"
            "<dd>Import interferogram<p>"
            "(see preferences igram settings for path setup)"
            "</dd></dt>"
            "<dt><b>L</b></dt>"
            "Open interferogram (manually select interferogram from directory)"
            "</dd></dt>"
            "<h3><u>outline hot keys</u></h3>"
            "<dl>"
            "<dt><b>h</b></dt><dd>toggle outline (hide) on or off</dd>"
            "<dt><b>space bar</b></dt><dd>toggle edge zoom on or off</dd>"
            "<dt><b>f</b></dt><dd>zoom to full image</dd>"
            "<dt><b>scroll wheel</b></dt><dd>zoom image</dd>"
            "<dt><b>ctrl scroll wheel</b></dt><dd>increase/decrease diameter of outline.</dd>"
            "<dt><b> +/-</b></dt><dd> expand or contract outline.</dd>"
            "<dt><b>arrow keys</b><dt><dd>move outline.</dd>"
            "<dl>"

            "</body></html>";

    QMessageBox msg;
    msg.setIconPixmap(QPixmap(":/error.svg"));
    msg.setText(msgtext);
    msg.setStandardButtons(QMessageBox::Ok);
    msg.setDefaultButton(QMessageBox::Ok);
    QSpacerItem* horizontalSpacer = new QSpacerItem(800, 0, QSizePolicy::Minimum, QSizePolicy::Expanding);
    QGridLayout* layout = (QGridLayout*)msg.layout();
    layout->addItem(horizontalSpacer, layout->rowCount(), 0, 1, layout->columnCount());
    msg.exec();
}


void MainWindow::on_actionLoad_wave_fronts_from_multiple_directories_triggered()
{
    QSettings set;
    QString lastPath = set.value("lastPath",".").toString();
    QFileDialog dialog;
    QStringList files;
    dialog.setFileMode(QFileDialog::Directory);
    dialog.setOption(QFileDialog::DontUseNativeDialog, true);
    dialog.setDirectory(lastPath);

    QListView *listView = dialog.findChild<QListView*>("listView");
    if (listView) {
        listView->setSelectionMode(QAbstractItemView::MultiSelection);
    }

    QTreeView *treeView = dialog.findChild<QTreeView*>();
    if (treeView) {
        treeView->setSelectionMode(QAbstractItemView::MultiSelection);
    }

    QStringList selectedDirectories;
    if (dialog.exec()) {
        selectedDirectories = dialog.selectedFiles();
        foreach (QString fn,selectedDirectories){
            QFileDialog dialog(this, "load wave front file", fn, tr("wft(*.wft)"));
            dialog.setFileMode(QFileDialog::ExistingFiles);
            dialog.setNameFilter(tr("wft (*.wft)"));

            if (dialog.exec()) {
                QStringList fileNames = dialog.selectedFiles();
                if (fileNames.size() > 0){
                   files << dialog.selectedFiles();
                }
            }
        }
        openWaveFrontonInit(files);
    }

}

#include "astigpolargraph.h"
void MainWindow::on_actionastig_in_polar_triggered()
{
    surfaceAnalysisTools *saTools = surfaceAnalysisTools::get_Instance();
    QList<int> list = saTools->SelectedWaveFronts();

    QList<astigSample> samples;
    foreach(int i, list){
        wavefront *wf = m_surfaceManager->m_wavefronts[i];
        astigSample sample(wf->name, wf->InputZerns[4], wf->InputZerns[5]);
        samples << sample;
    }
    astigPolargraph * graph = new astigPolargraph(samples);
    connect(graph, &astigPolargraph::waveSeleted, m_surfaceManager, &SurfaceManager::wavefrontDClicked);
    QScreen *screen = QGuiApplication::primaryScreen();
    QSizeF physicalSize = screen->availableSize();
    graph->resize(physicalSize.width()/2,physicalSize.height()/2);

    graph->exec();
    graph->disconnect();
    delete graph;
}


void MainWindow::on_actionStop_auto_invert_triggered()
{
    m_surfaceManager->m_inverseMode = invNOTSET;
    m_mirrorDlg->updateAutoInvertStatus();
    //QMessageBox::information(this, "auto invert", "DFTFringe will now ask if it thinks it needs to invert a wave front.");
}

/*
    This is called With shortcut Qt::Key_U or by the live view automation loop
    It's a sort of easter egg for people using skysolve camera with their Bath setup.
 */
QString MainWindow::load_from_url(){
    // if live view is open use it
    QImage image;

    //if live view is not available.
    if (!m_viewDlg || !m_viewDlg->isVisible()){


        // Construct the URL with IP address and port
        QUrl url;
        url.setScheme("http"); // or "https" if using SSL
        url.setHost("192.168.50.5"); // Replace with your IP address
        url.setPort(5000); // Specify the port
        url.setPath("/downloadImage");
        showMessage("Connecting to " + url.toString(),1);
        //downloader.startDownload(url);

        QEventLoop loop;
        QNetworkAccessManager nam;
        QNetworkRequest req(url);
        QNetworkReply *reply = nam.get(req);
        connect(reply, &QNetworkReply::finished, &loop, &QEventLoop::quit);
        //connect(reply, &QNetworkReply::downloadProgress, this, [&](qint64 bytesReceived, qint64 bytesTotal){
        //    showMessage(QString("byes received %1").arg( bytesReceived) + QString(" total %1").arg(bytesTotal),1);
        //});
        loop.exec();
        QByteArray buffer = reply->readAll();
        QSettings set;
        QString dirPath = set.value("importIgramPath",".").toString();
        // Get the current date and time
        QDateTime currentDateTime = QDateTime::currentDateTime();

        // Format the date and time into a string suitable for a filename
        // Using "yyyyMMdd_HHmmss" for a clear, sortable format without illegal characters
        QString dateTimeString = currentDateTime.toString("yyyyMMdd_HHmmss");

        // Construct the full filename
        QString fileName = dirPath + "/" + dateTimeString +".jpg";
        // Create a QImage from the QByteArray

        if (image.loadFromData(buffer, "jpg")) { // Specify format if known, otherwise omit
            showMessage("Image loaded successfully " + fileName,1);
            // Now you can use the 'image' QImage object
            // Example: Save it to another file
            image.save(fileName, "JPG");
            importIgram();
        } else {
            showMessage("Failed to load image!",2);
        }
    }
    else {
       image =  m_viewDlg->getFrame();
       if (image.isNull()){
           return ("");

       }
    }
    QSettings set;
    QString dirPath = set.value("importIgramPath",".").toString();
    // Get the current date and time
    QDateTime currentDateTime = QDateTime::currentDateTime();

    // Format the date and time into a string suitable for a filename
    // Using "yyyyMMdd_HHmmss" for a clear, sortable format without illegal characters
    QString dateTimeString = currentDateTime.toString("yyyyMMdd_HHmmss");

    // Construct the full filename
    QString fileName = dirPath + "/" + dateTimeString +".jpg";

    image.save(fileName, "JPG");
    importIgram();
    return fileName;
}

void MainWindow::on_actionLive_view_triggered()
{
    hideAbracadabraOk();
    if (!m_viewDlg) {
            if (!m_liveViewRMSTimer){
                m_liveViewRMSTimer = new QTimer();
            }

            m_viewDlg = new LiveViewDialog(this);//("http://192.168.50.5:5000/video_feed");
            // compute the size of the current filter circle and set it to the viewDLG
            connect(m_liveViewRMSTimer, &QTimer::timeout, this, [this](){
                if (m_viewDlg)
                    m_viewDlg->m_tmpShowLive = false;

            });
            connect(m_igramArea, &IgramArea::boundary, this, [this](CircleOutline outside, bool cropped, QPointF offset) {

                if (cropped){
                    outside.translate(offset);
                }

                m_viewDlg->setOutsidecircle(outside.m_center, outside.m_radius);
            });

            // Automatically nullify the pointer when Qt deletes the dialog on close
            connect(m_viewDlg, &QObject::destroyed, this, [this]() {
                m_viewDlg = nullptr;
            });

            connect(m_viewDlg, &LiveViewDialog::igramCaptured, this, &MainWindow::load_from_url);
            // Connect the Start button on the dialog to trigger your analysis loop
            connect(m_viewDlg->startAnalysisBtn, &QPushButton::clicked, this, [this]() {
                // Using single-shot timer ensures the click event finishes before entering the loop
                QTimer::singleShot(0, this, &MainWindow::startLiveButton_clicked);
            });

            // Connect the Stop button to signal the loop to terminate
            connect(m_viewDlg->stopAnalysisBtn, &QPushButton::clicked, this,&MainWindow::stopLiveButton_clicked);

            // Connect the Stop button to signal the loop to terminate
            connect(m_viewDlg, &LiveViewDialog::streamDisconnected, this, &MainWindow::stopLiveButton_clicked);
            connect(m_viewDlg->pauseAnalyBtn, &QPushButton::clicked,this,  &MainWindow::pauseLiveButton_clicked);

            connect(m_viewDlg->imageLabel, &LiveImageView::mirrorDefined, this, [this](const QPointF center, double radius){

                m_igramArea->blockSignals(true);
                m_igramArea->setOutsideOutline(center,radius);
                m_igramArea->blockSignals(false);

            });
            connect(m_viewDlg, &LiveViewDialog::blueCircle, m_dftArea,&DFTArea::mouseMovedExternal);
            connect(m_dftArea, &DFTArea::filterSizeScale, m_viewDlg, &LiveViewDialog::setCenterFilter );
            connect(m_viewDlg, &LiveViewDialog::autoOutLine, m_igramArea, &IgramArea::autoTraceOutline);
            connect(m_viewDlg, &LiveViewDialog::outlineOk, this,[this](){
                m_igramArea->nextStep();
            });
            m_viewDlg->show();
        } else {
            // If it's already open, just bring it to the front
            m_viewDlg->raise();
            m_viewDlg->activateWindow();
        }

    m_viewDlg->show();
}

void MainWindow::startLiveButton_clicked() {

    // If already running, do nothing or treat as restart
    if (m_liveState == State_Running) return;

    if (m_liveState == State_Stopped) {
        // Fresh start: clear previous average data
        m_liveValidCount = 0;
        m_liveSum.release();
        if (!m_liveAverageWf) {
            m_liveAverageWf = new wavefront;
        }
    }
    setLiveViewMode(true);
    m_liveState = State_Running;
    m_viewDlg->startAnalysisBtn->hide();
    m_viewDlg->pauseAnalyBtn->setText("Pause");
    m_viewDlg->pauseAnalyBtn->show();
    m_viewDlg->stopAnalysisBtn->show();
    m_viewDlg->saveAverageBtn->hide();
    m_viewDlg->grabButton->hide();
    m_viewDlg->OutlineBtn->hide();
    m_viewDlg->OutlineOkBtn->hide();



    // If the loop was completely stopped, start the execution flow again
    if (!m_liveLoopActive) {
        runLiveAnalysisLoop();
    }
}

void MainWindow::pauseLiveButton_clicked() {
    if (m_liveState == State_Running) {
        m_liveState = State_Paused;
        m_viewDlg->pauseAnalyBtn->setText("Resume");
        m_viewDlg->grabButton->show();
        m_viewDlg->OutlineBtn->show();
        m_viewDlg->OutlineOkBtn->show();
        setLiveViewMode(false);


    } else if (m_liveState == State_Paused) {
        m_liveState = State_Running;
        m_viewDlg->pauseAnalyBtn->setText("Pause");
        m_viewDlg->saveAverageBtn->hide();
        m_igramArea->hide();
        m_dftArea->hide();
        m_viewDlg->grabButton->hide();
        m_viewDlg->OutlineBtn->hide();
        m_viewDlg->OutlineOkBtn->hide();

        setLiveViewMode(true);


    }
}

void MainWindow::stopLiveButton_clicked() {
    m_liveState = State_Stopped;
    m_liveLoopActive = false;
    m_viewDlg->pauseAnalyBtn->setText("Pause");
    m_viewDlg->pauseAnalyBtn->hide();
    m_viewDlg->stopAnalysisBtn->hide();
    m_viewDlg->startAnalysisBtn->show();
    m_viewDlg->saveAverageBtn->hide();
    m_viewDlg->grabButton->show();
    m_viewDlg->OutlineBtn->show();
    m_viewDlg->OutlineOkBtn->show();
    setLiveViewMode(false);

}

void MainWindow::setLiveViewMode(bool active) {
    if (active) {
        // --- LOCKDOWN: Enter Live Mode ---
        ui->tabWidget->setCurrentIndex(2);
        m_igramArea->setUpdatesEnabled(false);
        scrollAreaDft->setUpdatesEnabled(false);

        // Sever automatic tab-switching signals during loop execution
        disconnect(m_igramArea, &IgramArea::showTab, ui->tabWidget, &QTabWidget::setCurrentIndex);
        disconnect(m_surfaceManager, &SurfaceManager::showTab, ui->tabWidget, &QTabWidget::setCurrentIndex);

        m_ogl->setLivePreviewMode(true);
    } else {
        // --- RESTORATION: Exit Live Mode ---
        m_igramArea->show();
        connect(m_igramArea, &IgramArea::showTab, ui->tabWidget, &QTabWidget::setCurrentIndex);
        connect(m_surfaceManager, &SurfaceManager::showTab, ui->tabWidget, &QTabWidget::setCurrentIndex);

        m_dftArea->show();

        ui->tabWidget->blockSignals(false);
        ui->tabWidget->setUpdatesEnabled(true);

        scrollAreaDft->setUpdatesEnabled(true);
        m_igramArea->setUpdatesEnabled(true);

        m_ogl->setLivePreviewMode(false);

    }
}
void MainWindow::runLiveAnalysisLoop() {
    if (m_liveLoopActive) return;
    static mirrorDlg *md = mirrorDlg::get_Instance();
    m_liveLoopActive = true;
    double z8Null = md->z8 * md->cc;
    cv::Scalar mean;
    cv::Scalar stddev;
    QFont tFont("Serif", 18);

    // Reset average tracking for the start of the session
    m_liveValidCount = 1;
    m_liveSum.release();

    int totalFrames = 1; // Local frame counter for non-averaged views
    m_viewDlg->loopRunning = true;
   // have the 3D view switch to a widget that does not blink

    bool computeAverage = m_viewDlg->averageMode->isChecked();
    while (m_liveState != State_Stopped && !m_viewDlg->m_stopRequested) {

        computeAverage = m_viewDlg->averageMode->isChecked();
        bool displayAverage = computeAverage;
        QApplication::processEvents();

        // ---------------------------------------------------------------------
        // PAUSED STATE HANDLER
        // ---------------------------------------------------------------------
        if (m_liveState == State_Paused) {
            QApplication::processEvents();

            if (m_liveAverageWf && computeAverage) {
                m_viewDlg->saveAverageBtn->show();
            }

            if (m_viewDlg->saveAverage && m_liveAverageWf) {
                // Store a DEEP COPY snapshot so future frame accumulation won't alter this saved record
                wavefront *savedAvg = new wavefront(*m_liveAverageWf);
                savedAvg->name = QString("Average_%1").arg(m_liveValidCount - 1);

                m_surfaceManager->m_wavefronts << savedAvg;
                m_surfTools->addWaveFront(savedAvg->name);
                m_viewDlg->saveAverage = false;
            }
            continue;
        }

        if (m_liveState == State_Stopped) break;



        // 2. Open the saved image in the pipeline
        QImage img = m_viewDlg->getFrame();

        m_igramArea->openImage(img, true, QString("stream%1").arg(m_liveValidCount));
        QApplication::processEvents();
        if (m_liveState == State_Stopped) break;

        // 3. Check outline validity
        if (m_igramArea->m_outside.m_radius == 0) {
            m_viewDlg->statusLeft->setText(
                        "<span style='color: white; background-color: red;'>  The outline is NOT valid for this image    </span>"
                        );
            break;
        }

        QApplication::processEvents();
        if (m_liveState == State_Stopped) break;

        // 4. Advance through processing steps
        m_igramArea->nextStep();
        QApplication::processEvents();
        if (m_liveState == State_Stopped) break;

        // 5. Switch to DFT tab and generate surface
        ui->tabWidget->setCurrentIndex(2);
        m_dftTools->wasPressed = true;

        m_dftArea->makeSurface();

        QApplication::processEvents();
        if (!m_dftArea->success || m_surfaceManager->m_wavefronts.isEmpty()) {
            qDebug() << "Warning: Surface generation failed or wavefront list empty. Skipping frame.";
            continue;
        }

        // Deep copy the newly generated wavefront from m_wavefronts.back()
        wavefront *wf = new wavefront(*m_surfaceManager->m_wavefronts.back());

        if (!(m_viewDlg->FirstWaveFrontSeen) && m_viewDlg->autoRMSatStarup->isChecked()) {
            m_viewDlg->maxRMS->setValue(wf->std * m_viewDlg->RMSMargin->value());
            m_viewDlg->FirstWaveFrontSeen = true;
        }

        // Defensive check: Ensure matrix data is allocated
        if (wf->workData.empty() || wf->workData.rows <= 0 || wf->workData.cols <= 0) {
            qDebug() << "Error: Wavefront workData is empty or invalid!";
            delete wf;
            continue;
        }


        // ---------------------------------------------------------------------
        // ACCUMULATION / AVERAGE CALCULATION
        // ---------------------------------------------------------------------
        m_viewDlg->m_tmpShowLive = false;
        if (computeAverage) {
            if (wf->std > m_viewDlg->maxRMS->value()) {
                m_viewDlg->m_tmpShowLive = true;
                m_liveViewRMSTimer->start(2000); // Display live for 2 seconds
            } else {
                // First valid frame in the averaging run
                if (m_liveValidCount == 1 || m_liveSum.empty()) {
                    m_liveSum = cv::Mat::zeros(wf->workData.rows, wf->workData.cols, wf->workData.type());
                    m_liveDataSum = cv::Mat::zeros(wf->workData.rows, wf->workData.cols, wf->data.type());
                    if (m_liveAverageWf) {
                        delete m_liveAverageWf;
                    }
                    m_liveAverageWf = new wavefront(*wf); // Deep copy initial wavefront properties
                    m_liveAverageWf->m_origin = WavefrontOrigin::Average;
                }

                // Verify dimensions before accumulating
                if (m_liveSum.rows == wf->workData.rows && m_liveSum.cols == wf->workData.cols) {
                    m_liveSum += wf->workData;
                    m_liveDataSum += wf->data;

                    cv::Mat result = m_liveSum / static_cast<double>(m_liveValidCount);

                    // Compute statistics strictly inside the pupil mask
                    cv::meanStdDev(result, mean, stddev, m_liveAverageWf->mask);

                    // Update surface matrices and calculated statistics
                    m_liveAverageWf->workData = result.clone();
                    m_liveAverageWf->data = result.clone();
                    m_liveAverageWf->nulledData = result.clone();
                    m_liveAverageWf->std = stddev[0] * md->lambda / outputLambda;
                    m_liveAverageWf->mean = mean[0];
                    if (!m_viewDlg->m_tmpShowLive) {
                        m_ogl->m_surface->setSurface(m_liveAverageWf);
                    }

                    m_liveValidCount++;
                } else {
                    m_viewDlg->statusRight->setText( "Error: Mismatched matrix dimensions during live accumulation!");
                    stopLiveButton_clicked();  // cancel loop
                }
            } // end RMS check
        }

        // If displaying current frame, update 3D view
        if (!displayAverage || m_viewDlg->m_tmpShowLive) {
            m_ogl->m_surface->setSurface(wf);
        }

        // 6. RENDER SURFACE
        img = m_ogl->m_surface->render(1000, 1000);
        m_ogl->m_liveLabel->setPixmap(QPixmap::fromImage(img));
        // Update UI Status Bar
        QString statusRightText;

        if (computeAverage) {
            QString liveMsg = "";
            if (m_viewDlg->m_tmpShowLive) {
                liveMsg = "<span style='color: white; background-color: red;'>  &nbsp;RMS too big &nbsp;  </span>";
            }
            statusRightText = QString("Averaged: %1 | Avg RMS: %2  %3")
                    .arg(m_liveValidCount - 1)
                    .arg(m_liveAverageWf->std, 0, 'f', 3)
                    .arg(liveMsg);
        } else {
            qDebug() << "rms" << wf->std;
            statusRightText = QString("Frame: %1 | RMS: %2")
                    .arg(totalFrames)
                    .arg(wf->std, 0, 'f', 3);
        }
        double value = 1.;

        int ndx = m_viewDlg->zernListWidget->currentRow() -1;

        if (ndx == -1){ // do best fit conic
            value = wf->InputZerns[8]/m_mirrorDlg->z8;
        }
        else value = wf->InputZerns[ndx];
        if (ndx == 8){  // if primary SA then remove null if needed
            if (m_mirrorDlg->doNull){
                value -= z8Null;
                qDebug() << "sa" << value;
            }
        }
         m_viewDlg->history->addSample(m_liveAverageWf->std,value);
        m_viewDlg->statusRight->setText(statusRightText);


        // Wavefront list cleanup & memory management
        bool discardFrame = (wf->std > m_viewDlg->maxRMS->value()) || m_viewDlg->deleteIntermidiateWaveFront->isChecked();
        if (discardFrame) {
            m_surfaceManager->m_wavefronts.removeLast();
            m_surfTools->deleteLast();
            m_surfaceManager->m_wf = nullptr;
        }

        // Free our local temporary wavefront
        delete wf;

        QThread::msleep(200);
        totalFrames++;
    }

    // -------------------------------------------------------------------------
    // LOOP EXIT: SAVE FINAL AVERAGE IF APPLICABLE
    // -------------------------------------------------------------------------
    if (computeAverage  && m_liveAverageWf && m_liveValidCount > 1) {
        wavefront *savedAvg = new wavefront(*m_liveAverageWf);
        m_liveDataSum /= m_liveValidCount;
        savedAvg->data = m_liveDataSum.clone();
        savedAvg->m_origin = WavefrontOrigin::Average;
        savedAvg->wasSmoothed = false;
        savedAvg->dirtyZerns = true;

        savedAvg->regions.clear();
        m_surfaceManager->makeMask(savedAvg);
        m_surfaceManager->generateSurfacefromWavefront(savedAvg);

        savedAvg->name = QString("Average_%1").arg(m_liveValidCount - 1);

        m_surfaceManager->m_wavefronts << savedAvg;
        m_surfTools->addWaveFront(savedAvg->name);
        m_viewDlg->saveAverage = false;
        m_surfaceManager->m_currentNdx = m_surfaceManager->m_wavefronts.size()-1;

        m_surfaceManager->m_surfaceTools->select(m_surfaceManager->m_currentNdx);
    }

    // Reset UI & Loop State Flags
    m_liveLoopActive = false;
    m_viewDlg->m_stopRequested = false;
    m_viewDlg->loopRunning = false;
    m_liveState = State_Stopped;

}



void MainWindow::on_actionReset_to_Factory_Defaults_triggered()
{
    // 1. Show the confirmation warning box
        QMessageBox::StandardButton reply;
        reply = QMessageBox::warning(this,
                                      "Reset Settings",
                                      "Do you really want to reset all settings to factory defaults?\nThis cannot be undone.",
                                      QMessageBox::Yes | QMessageBox::No);

        // 2. Proceed only if the user clicks "Yes"
        if (reply == QMessageBox::Yes) {
            QSettings settings;
            QString filePath = settings.fileName();

            // Clear all keys
            settings.clear();
            settings.sync();

            // Optional: Delete the underlying file for a complete hard reset
            if (QFile::exists(filePath)) {
                QFile::remove(filePath);
            }

            qDebug() << "Settings have been reset to factory defaults.";

            // Optional: Notify the user or prompt them to restart the app
            QMessageBox::information(this, "Reset Complete", "Settings have been reset. Please restart the application.");
        }
}

// Helper to copy keys between any two QSettings instances
void copySettingsData(QSettings &src, QSettings &dest) {
    QStringListIterator it(src.allKeys());
    while (it.hasNext()) {
        QString key = it.next();
        dest.setValue(key, src.value(key));
    }
}


void MainWindow::on_actionSave_settomgs_to_a_file_triggered()
{
    QString filePath = QFileDialog::getSaveFileName(this,
                                                    "Export Settings",
                                                    "my_app_settings.ini",
                                                    "Settings Files (*.ini)");
    if (filePath.isEmpty()) {
        return; // User cancelled
    }

    QSettings liveSettings;
    liveSettings.sync();

    // Open an INI file target
    QSettings exportFile(filePath, QSettings::IniFormat);
    exportFile.clear(); // Clear old content in the target file if it exists

    copySettingsData(liveSettings, exportFile);
    exportFile.sync();

    QMessageBox::information(this, "Export Successful", "Your settings have been successfully exported.");

}


void MainWindow::on_actionRestore_settings_from_a_file_triggered()
{
    QString filePath = QFileDialog::getOpenFileName(this,
                                                    "Import Settings",
                                                    "",
                                                    "Settings Files (*.ini)");
    if (filePath.isEmpty()) {
        return; // User cancelled
    }

    QMessageBox::StandardButton reply = QMessageBox::warning(this,
                                  "Import Settings",
                                  "Importing settings will overwrite your current configuration. Continue?",
                                  QMessageBox::Yes | QMessageBox::No);

    if (reply != QMessageBox::Yes) {
        return;
    }

    QSettings importFile(filePath, QSettings::IniFormat);
    QSettings liveSettings;

    // Clear current registry settings and replace with imported ones
    liveSettings.clear();
    copySettingsData(importFile, liveSettings);
    liveSettings.sync();

    QMessageBox::information(this, "Import Complete", "Settings have been restored. Please restart the application for all changes to take effect.");
}

