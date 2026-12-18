/******************************************************************************
**
**  Copyright 2016 Dale Eason
**  This file is part of DFTFringe
**  is free software: you can redistribute it and/or modify
** it under the terms of the GNU General Public License as published by
** the Free Software Foundation version 3 of the License

** DFTFringe is distributed in the hope that it will be useful,
** but WITHOUT ANY WARRANTY; without even the implied warranty of
** MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
** GNU General Public License for more details.
**
** You should have received a copy of the GNU General Public License
** along with DFTFringe.  If not, see <http://www.gnu.org/licenses/>.

****************************************************************************/
#include "escapecancel.h"
#include "surfacemanager.h"
#include "spdlog/spdlog.h"
#include <limits>
#include <cmath>
#include <QWidget>
#include <opencv2/opencv.hpp>
#include <QtWidgets/QMessageBox>
#include <QDateTime>
#include <QDir>
#include <QDebug>
#include "mainwindow.h"
#include "zernikeprocess.h"
#include "zernikedlg.h"
#include <QMessageBox>
#include <QTextStream>
#include <QHash>
#include <QLocale>
#include <QPageSize>
#include <qwt_plot.h>
#include <qwt_plot_curve.h>
#include <qwt_plot_grid.h>
#include <qwt_symbol.h>
#include <qwt_legend.h>
#include <qwt_text.h>
#include <qwt_plot_renderer.h>
#include <qwt_interval_symbol.h>
#include <qwt_plot_intervalcurve.h>
#include <qwt_scale_engine.h>
#include <algorithm>
#include <vector>
#include "zernikeprocess.h"
#include "zernikepolar.h"
#include "zapm_interface.h"
#include <QTimer>
#include <qprinter.h>
#include "rotationdlg.h"
#include <qwt_scale_draw.h>
#include "zernikes.h"
#include <qwt_abstract_scale.h>
#include <qwt_plot_histogram.h>
#include "simulationsview.h"
#include "standastigwizard.h"
#include "standfit.h"
#include "igramaccuracy.h"
#include "subtractwavefronatsdlg.h"
#include <QTextDocument>
#include <qwt_plot_marker.h>
#include <qwt_symbol.h>
#include <QTabWidget>
#include <QPrintDialog>
#include <QSplitter>
#include <QLayout>
#include "settingsGeneral2.h"
#include "foucaultview.h"
#include "myutils.h"
#include "contourview.h"
#include "circlefit.h"
#include "utils.h"
#include "wavefrontfilterdlg.h"
#include "reportdlg.h"
#include "Circleoutline.h"
#include <math.h>
#include "transformwavefrontdlg.h"
#include "oglrendered.h"
#include "ui_oglrendered.h"
#include "astigpolargraph.h"
#include "utils.h"
#include "cnpy.h"

double outputLambda;
double bilinear(cv::Mat mat, cv::Mat mask, double x, double y)
{

    int w = mat.rows;
    int h = mat.cols;

    // bilinear interpolation to compute  pixel from its
    // four neighbors
    if (x < 0)
        return 0;
    if (y < 0)
        return 0;
    if (x >= w)
        return 0.;
    if (y >= h)
        return 0.;

    int fx = floor(x);
    int fy = floor(y);

    double a = x - fx;
    double b = y - fy;
    try {
        double f00 = mat.at<double>(fy,fx);
        // if not interpolation needed then return the anchor point
        if (a == 0.0 && b == 0.0)
            return f00;

        if (fy >= h-1)
        {
                return 0.;
        }

        if (fx >= w-1)
        {
            return 0.;
        }

        // some of 4 nearest points may be masked - say by a region mask or an inner or outer edge of mirror
        // so let's set 4 booleans to see which of the 4 are masked
        bool f00inside = mask.at<uchar>(fy,fx);
        double f01 = mat.at<double>(fy+1, fx);//[fx + (fy + 1) * w];
        bool f01inside = mask.at<uchar>(fy+1,fx);
        double f11 = mat.at<double>(fy+1,fx+1);//[fx + 1 + (fy+1) * w];
        bool f11inside = mask.at<uchar>(fy+1,fx+1);
        double 	f10 = mat.at<double>(fy,fx+1);//[ndx_src + 1];
        bool f10inside = mask.at<uchar>(fy,fx+1);

        // full bilinear
        if (f00inside && f01inside && f10inside && f11inside)
            // nothing masked.  Do standard bilinear
            return f00 + a *( f10 - f00) + b * (f01 - f00) +
                    a * b * (f00 + f11 - f10 - f01);
        {
            // not all four corners are inside boundary  find which two are and to linear.
            if (f00inside && f10inside){
                return f00 +  a * (f10-f00);
            }
            if (f00inside && f01inside){
                return f00 + b * (f01 - f00);
            }
            if (f01inside && f11inside){
                return f01 + a * (f11 - f01);
            }
            if (f11inside && f10inside){
                return f10 + b * (f11 - f10);   // vertical pair: weight b, not a
            }

            // Only one inside
            if(f00inside) return f00;
            if (f01inside) return f01;
            if (f10inside) return f10;
            if (f11inside) return f11;

            // none were inside boundary so go look in the other direction.
            double sum = 0.;
            int cnt = 0;
            int u = 2;
            for (int del = 1; del <= u; ++del){
                if (fy+del > h) continue;
                if (fy -del < 0) continue;
                if (fx +del > w) continue;
                if (fx - del < 0) continue;

                if (mask.at<uchar>(fy+del,fx) != 0){
                    sum += mat.at<double>(fy+del, fx);
                    ++cnt;
                }
                if (mask.at<uchar>(fy-del,fx)!= 0){
                    sum += mat.at<double>(fy-del, fx);
                    ++cnt;
                }
                if (mask.at<uchar>(fy,fx+del)!= 0){
                    sum += mat.at<double>(fy,fx+del);
                    ++cnt;
                }
                if (mask.at<uchar>(fy,fx-del)!= 0){
                    sum += mat.at<double>(fy,fx-del);
                    ++cnt;
                }
                if (mask.at<uchar>(fy+del,fx+del)!= 0){
                    sum += mat.at<double>(fy+del, fx+del);
                    ++cnt;
                }
                if (mask.at<uchar>(fy-del,fx-del)!= 0){
                    sum += mat.at<double>(fy-del, fx-del);
                    ++cnt;
                }
            }
            if (cnt > 0){
                sum /= cnt;
                return sum;
            }
            return 0.;

        }

    }
    catch (...)  // would like to catch just access violations here but this was quick.
    {
        qDebug() << "except";
        return 0.0;
    }
}
void expandBorder(wavefront *wf){
    double cx, cy;
    cx = wf->m_outside.m_center.rx();
    cy = wf->m_outside.m_center.ry();
    double rad = wf->m_outside.m_radius-2;
    double r2 = rad * rad;
    double rc2 = wf->m_inside.m_radius * wf->m_inside.m_radius;
    cv::Mat centerMask;
    if (wf->m_inside.m_radius){
        centerMask = cv::Mat::ones(wf->data.size(), CV_8UC1);
        uchar zero = 0;
        fillCircle(centerMask, wf->m_inside.m_center.x(), wf->m_inside.m_center.y(),
                   wf->m_inside.m_radius, &zero);
    }
    for (int y = 0; y < wf->data.rows; ++y){
        double y1 = (double)(y - cy);
        double v = y1/rad;
        for (int x = 0; x < wf->data.cols; ++x){
            double x1 = (double)(x - cx);
            double u = x1/rad;
            double rho = sqrt(u * u + v * v);
            if (rho > 1.){

                double D = (x1 * x1 + y1 * y1);
                double alpha = r2/D;
                double xr = alpha * x1 + cx;
                double yr = alpha * y1 + cy;

                wf->nulledData.at<double>(y,x) = bilinear(wf->nulledData,wf->mask, xr,yr);
            }
            if (wf->m_inside.m_radius && centerMask.at<uchar>(y,x) == 0){
                double x1 = (double)(x - wf->m_inside.m_center.x());
                double y1 = (double)(y - wf->m_inside.m_center.y());
                double u = x1 /( wf->m_inside.m_radius+2);
                double v = y1 / (wf->m_inside.m_radius+2);
                double rho = sqrt(u * u + v * v);
                if (rho > .1 && rho <= 1.){
                    double D = (x1 * x1 + y1 * y1);
                    double alpha = rc2/D;
                    double xr = alpha * x1 + wf->m_inside.m_center.x();
                    double yr = alpha * y1 + wf->m_inside.m_center.y();
                    wf->nulledData.at<double>(y,x) = bilinear(wf->nulledData,centerMask, xr,yr);
                }
            }

        }
    }
}

class wftNameScaleDraw: public QwtScaleDraw
{
public:
    QVector<wavefront*> names;
    int currentNdx;
    wftNameScaleDraw(const QVector<wavefront*> &nameList, int nx)
    {
        names = nameList;
        currentNdx = nx;
        setTickLength( QwtScaleDiv::MajorTick, 10 );
        setTickLength( QwtScaleDiv::MinorTick, 1 );
        setTickLength( QwtScaleDiv::MediumTick, 5 );

        setLabelRotation( -45.0 );
        setLabelAlignment( Qt::AlignLeft | Qt::AlignVCenter );

        setSpacing( 5 );
    }
    virtual QwtText label( double value ) const
    {
        if (value >= names.size())
            return QString("");
        QString n = names[int(((int)value + currentNdx) % names.size())]->name;
        QStringList l = n.split("/");
        if (l.size() > 1)
            n = l[l.size()-2] + "/"+ l[l.size()-1];
        return n;
    }
};

class StrehlScaleDraw: public QwtScaleDraw
{
public:
    StrehlScaleDraw()
    {

    }
    virtual QwtText label( double value ) const
    {
        double st =(2. *M_PI * value);
        st *= st;
        const double  e = 2.7182818285;
        double strl = pow(e,-st);
        return QString("%1").arg(strl, 6, 'f', 3);
    }
};

class ZernScaleDraw: public QwtScaleDraw
{
public:
    QVector<QString> m_names;
    ZernScaleDraw(const QVector<QString> &names)

    {
        m_names = names;
        setTickLength( QwtScaleDiv::MajorTick, 10 );
        setTickLength( QwtScaleDiv::MinorTick, 1 );
        setTickLength( QwtScaleDiv::MediumTick, 5 );

        setLabelRotation( -60.0 );
        setLabelAlignment( Qt::AlignLeft | Qt::AlignVCenter );

        setSpacing( 5 );
    }

    virtual QwtText label( double value ) const
    {
        if (value == 2.){
            QwtText x( QString("wave front RMS"));
            x.setColor(Qt::red);

            return x;
        }
        if (value < 4)
            return QString("");
        if (value > m_names.size() +3)
            return QString("");
        QString str = m_names[int(value-4)];
        QwtText t(str);
        if (value == 6.)
            t.setColor(Qt::red);
        return t;

    }
};
// --- PROCESS ---
// Start processing data.
void SurfaceManager::generateSurfacefromWavefront(int wavefrontNdx) {

    wavefront *wf = m_wavefronts[wavefrontNdx];
    generateSurfacefromWavefront(wf);
    surfaceGenFinished();
}

void SurfaceManager::generateSurfacefromWavefront(wavefront * wf){
    zernikeProcess &zp = *zernikeProcess::get_Instance();
    if (wf->zernEnablesApplied.size() != zernEnables.size()) {
        wf->zernEnablesApplied.resize(zernEnables.size(), true);
    }
    wf->zernEnablesApplied = zernEnables;
    wf->gbEnabled = m_GB_enabled;
    wf->gbValue = m_gbValue;

    if (wf->dirtyZerns){
        if (mirrorDlg::get_Instance()->isEllipse()){
            wf->nulledData = wf->data.clone();
            if (wf->gbEnabled){

                // compute blur radius
                int gaussianRad = 2 * wf->m_outside.m_radius * wf->gbValue * .01;
                gaussianRad &= 0xfffffffe;

                ++gaussianRad;

                qDebug() << "Blurr" << gaussianRad;
                cv::GaussianBlur( wf->nulledData.clone(), wf->workData,
                                      cv::Size( gaussianRad, gaussianRad ),0,0,cv::BORDER_REFLECT);
            }
            else {
                wf->workData = wf->data.clone();
            }
            wf->InputZerns = std::vector<double>(zp.m_norms.size(), 0);
            wf->dirtyZerns = false;


            return;
        }
        //compute zernike values

        mirrorDlg *md = mirrorDlg::get_Instance();
        zp.unwrap_to_zernikes(*wf);

		//
		// AUTO INVERT CODE STARTS HERE
		//

        if (!m_ignoreInverse &&
		    wf->m_manuallyInverted == false &&      // don't auto-invert if user already manually inverted
			wf->m_origin == WavefrontOrigin::Igram) // only auto-invert if wavefront created from processed igram
        {
            if (m_inverseMode==invNOTSET)
            {
                // Temporarily restore cursor so QMessageBox does not show waitCursor
                // QGuiApplication::setOverrideCursor do stack so we will go back to previous state (any state)
                QGuiApplication::setOverrideCursor(QCursor(Qt::ArrowCursor));
                autoInvertDlg dlg_ai;
                dlg_ai.setMainLabel("Your wavefront may be inverted.  What do you want to do?");
                dlg_ai.enableConic(md->cc != 0);
                dlg_ai.exec();
                QGuiApplication::restoreOverrideCursor();
                md->updateAutoInvertStatus();
            }
            bool reverse = false;
            if (m_inverseMode == invCONIC)
            {
                if (md->cc != 0.0 && md->cc * wf->InputZerns[8] < 0.)
                    reverse = true;
            } else if (m_inverseMode == invINSIDE)
            {
                if (wf->InputZerns[3]>0)
                    reverse = true;
            } else if (m_inverseMode == invOUTSIDE)
            {
                if (wf->InputZerns[3]<0)
                    reverse = true;
            }
            if (reverse){
                wf->data *= -1;
                zp.unwrap_to_zernikes(*wf);
            }
        }

		//
		// AUTO INVERT CODE ENDS HERE/
		//

        ((MainWindow*)parent())-> zernTablemodel->setAppliedEnables(&wf->zernEnablesApplied);
        ((MainWindow*)parent())-> zernTablemodel->setValues(wf->InputZerns, !wf->useSANull);
        ((MainWindow*)parent())-> zernTablemodel->update();
        // fill in void from obstruction of igram.
        zp.fillVoid(*wf);
        makeMask(wf, true);
        // null out desired terms.
        wf->nulledData = zp.null_unwrapped(*wf, wf->InputZerns, zernEnables,0,Z_TERMS   );
        wf->dirtyZerns = false;
    }

    wf->workData = wf->nulledData.clone();


        if (wf->gbEnabled){
            // compute blur radius
            int gaussianRad = 2 * wf->m_outside.m_radius * wf->gbValue * .01;

            gaussianRad &= 0xfffffffe;
            ++gaussianRad;

            //std::chrono::milliseconds ms = std::chrono::duration_cast< std::chrono::milliseconds >(
            //    std::chrono::system_clock::now().time_since_epoch());

            CropGaussianBlur(wf->nulledData, wf->workData, gaussianRad, wf->m_outside, workingInside(*wf));

            //std::chrono::milliseconds ms2 = std::chrono::duration_cast< std::chrono::milliseconds >(
            //    std::chrono::system_clock::now().time_since_epoch());

            //int duration = ms2.count() - ms.count();
            //spdlog::get("logger")->trace("guassian blur time in ms: {}", duration);
    }

    wf->nulledData.release();
}
cv::Mat SurfaceManager::computeWaveFrontFromZernikes(int wx, int wy, std::vector<double> &zerns, QVector<int> zernsToUse){
    wavefront *currentWf = getCurrent();
    cv::Mat result = cv::Mat::zeros(wy,wx, numType);
    if (currentWf == nullptr) {
        return result;
    }

    double rad = currentWf->m_outside.m_radius;
    double xcen = (wx-1)/2, ycen = (wy-1)/2;

    double rho;

    int maxZernToUse = 0;
    for (int value : zernsToUse) {
        if (value > maxZernToUse)
            maxZernToUse = value;
    }
    std::vector<bool> &en = (currentWf->zernEnablesApplied.empty()) ? zernEnables : currentWf->zernEnablesApplied;
    mirrorDlg *md = mirrorDlg::get_Instance();
    for (int i = 0; i <  wx; ++i)
    {
        double x1 = (double)(i - (xcen)) / rad;
        for (int j = 0; j < wy; ++j)
        {
            double y1 = (double)(j - (ycen )) /rad;
            rho = sqrt(x1 * x1 + y1 * y1);

            if (rho <= 1.)
            {
                double S1 = 0;
                double theta = atan2(y1,x1);
                zernikePolar zpolar(rho, theta, maxZernToUse+1);
                for (int ii = 0; ii < zernsToUse.size(); ++ii) {
                    int z = zernsToUse[ii];

                    if ( z == 3 && m_surfaceTools->m_useDefocus){
                        S1 += m_surfaceTools->m_defocus * zpolar.zernike(z);
                    }
                    else {
                        if (en[z]){
                            if (z == 8 && md->doNull)
                                S1 +=    md->z8 * zpolar.zernike(z);

                            S1 += zerns[z] * zpolar.zernike(z);
                        }
                    }
                }
                result.at<double>(j,i) = S1;
            }
            else
            {
                result.at<double>(j,i) = 0 ;
            }
        }
    }
    //cv::imshow("zernbased", result);
    //cv::waitKey(1);
    return result;
}

SurfaceManager *SurfaceManager::get_instance(QObject *parent, surfaceAnalysisTools *tools,
                                             ProfilePlot *profilePlot, contourView *contourPlot,
                                             SurfaceGraph *glPlot, metricsDisplay *mets){
    //static SurfaceManager m_instance{parent, tools, profilePlot, contourPlot, glPlot, mets};
    //return &m_instance;
    // Take care. This is non standard init for when the singleton is supposed to be deleted by parent
    // keeping original version will call class destructor and on_exit will try to clean up static variable m_instance. But the instance doesn't exist anymore.
    static SurfaceManager *m_instance = new SurfaceManager(parent, tools, profilePlot, contourPlot, glPlot, mets);
    return m_instance;
}

SurfaceManager::SurfaceManager(QObject *parent, surfaceAnalysisTools *tools,
                               ProfilePlot *profilePlot, contourView *contourView,
                               SurfaceGraph *glPlot, metricsDisplay *mets): QObject(parent),
    m_surfaceTools(tools),m_profilePlot(profilePlot), m_contourView(contourView),
    m_SurfaceGraph(glPlot), m_metrics(mets),m_gbValue(21),
    m_GB_enabled(false),m_currentNdx(-1),m_standAvg(0),insideOffset(0),outsideOffset(0),
    m_inverseMode(invNOTSET),m_ignoreInverse(false), m_standAstigWizard(nullptr), workToDo(0), m_wftStats(0)
{

    m_simView = SimulationsView::getInstance(0);

    pd = new QProgressDialog();
    pd->reset();

    connect (this,&SurfaceManager::progress, pd, &QProgressDialog::setValue);

    m_profilePlot->setWavefronts(&m_wavefronts);
    // create a timer for surface change update to all non current wave fronts
    m_waveFrontTimer = new QTimer(this);
    m_toolsEnableTimer = new QTimer(this);
    // setup signal and slot
    connect(m_waveFrontTimer, &QTimer::timeout,this, &SurfaceManager::backGroundUpdate);
    connect(m_toolsEnableTimer, &QTimer::timeout, this, &SurfaceManager::enableTools);

    connect(m_surfaceTools, &surfaceAnalysisTools::waveFrontClicked, this, &SurfaceManager::waveFrontClickedSlot);
    connect(m_surfaceTools, &surfaceAnalysisTools::centerMaskValue,this, &SurfaceManager::centerMaskValue);
    connect(m_surfaceTools, &surfaceAnalysisTools::outsideMaskValue,this, &SurfaceManager::outsideMaskValue);
    connect(m_surfaceTools, &surfaceAnalysisTools::surfaceSmoothGBEnabled, this, &SurfaceManager::surfaceSmoothGBEnabled);
    connect(m_surfaceTools, &surfaceAnalysisTools::surfaceSmoothGBValue, this, &SurfaceManager::surfaceSmoothGBValue);
    connect(m_surfaceTools, &surfaceAnalysisTools::wftNameChanged, this, &SurfaceManager::wftNameChanged);
    connect(this, &SurfaceManager::nameChanged, m_surfaceTools, &surfaceAnalysisTools::nameChanged);
    connect(m_metrics, &metricsDisplay::recomputeZerns, this, &SurfaceManager::computeZerns);
    connect(m_surfaceTools, &surfaceAnalysisTools::defocusChanged, this, &SurfaceManager::defocusChanged);
    connect(m_surfaceTools, &surfaceAnalysisTools::defocusSetup, this, &SurfaceManager::defocusSetup);
    connect(this, &SurfaceManager::currentNdxChanged, m_surfaceTools, &surfaceAnalysisTools::currentNdxChanged);
    connect(this, &SurfaceManager::deleteWavefront, m_surfaceTools, &surfaceAnalysisTools::deleteWaveFront);
    connect(m_surfaceTools, &surfaceAnalysisTools::deleteTheseWaveFronts, this, &SurfaceManager::deleteWaveFronts);
    connect(m_surfaceTools, &surfaceAnalysisTools::average,this, &SurfaceManager::averageWavefrontIndices);
    connect(m_surfaceTools, &surfaceAnalysisTools::accuracy,this, &SurfaceManager::igramAccuracy);
    connect(m_surfaceTools, &surfaceAnalysisTools::doxform,this, &SurfaceManager::transfrom);
    connect(m_surfaceTools, &surfaceAnalysisTools::invert,this,&SurfaceManager::invert);
    connect(m_surfaceTools, &surfaceAnalysisTools::filterWavefronts,this,&SurfaceManager::filter);
    connect(this, &SurfaceManager::enableControls,m_surfaceTools, &surfaceAnalysisTools::enableControls);
    connect(mirrorDlg::get_Instance(),&mirrorDlg::recomputeZerns, this, &SurfaceManager::computeZerns);
    connect(mirrorDlg::get_Instance(),&mirrorDlg::obstructionChanged, this, &SurfaceManager::ObstructionChanged);
    QSettings settings;
    m_GB_enabled = settings.value("GBlur", true).toBool();
    if (!settings.contains("gaussianRadiusConverted")){
            settings.setValue("gaussianRadiusConverted", true);
            settings.setValue("GBValue", 20);
    }
    m_gbValue = settings.value("GBValue", 20).toInt();
    //useDemoWaveFront();
    connect(Settings2::getInstance()->m_general, &SettingsGeneral2::outputLambdaChanged, this, &SurfaceManager::outputLambdaChanged);
    outputLambda = settings.value("outputLambda", 550.).toDouble();
    //useDemoWaveFront();
    surfaceSmoothGBValue(m_gbValue);
    initWaveFrontLoad();
}

SurfaceManager::~SurfaceManager(){
    spdlog::get("logger")->trace("SurfaceManager::~SurfaceManager");
    for(wavefront* wf : m_wavefronts){
        delete wf;
    }
    if(m_standAstigWizard != nullptr){
        m_standAstigWizard->close();
    }
}

void SurfaceManager::outputLambdaChanged(double val){
    outputLambda = val;
    computeZerns();
}
void DrawPoly(cv::Mat &data, QVector<std::vector<cv::Point> > poly){
    for (int n = 0; n < poly.size(); ++n){
        cv::Point points[1][poly[n].size()];
        for (unsigned int i = 0; i < poly[n].size(); ++i){

            points[0][i] = cv::Point(poly[n][i].x, data.rows - poly[n][i].y);

        }
        for (unsigned int j = 0; j < poly[n].size()-1; ++j){
            cv::line(data, points[0][j], points[0][j+1], cv::Scalar(0));

        }
        const cv::Point* ppt[1] = { points[0]};
        int npt[] = {(int) (poly[n].size()) };

        fillPoly( data, ppt, npt, 1, cv::Scalar(0), 8 );

    }
}

void SurfaceManager::makeMask(int waveNdx, bool useCenterCircle){
    makeMask(m_wavefronts[waveNdx], useCenterCircle);
}


void SurfaceManager::makeMask(wavefront *wf, bool useInsideCircle){
    int width = wf->data.cols;
    int height = wf->data.rows;
    double xm,ym;
    xm = wf->m_outside.m_center.x();
    ym = wf->m_outside.m_center.y();
    double radm =wf->m_outside.m_radius + outsideOffset-2;
    double rado = wf->m_inside.m_radius + insideOffset;
    if(rado > 0){
        rado += 1;
    }

    cv::Mat mask = cv::Mat::zeros(height,width,CV_8U);
    mirrorDlg &md = *mirrorDlg::get_Instance();

    if (!mirrorDlg::get_Instance()->isEllipse()){
        uchar v = 0xff;
        fillCircle(mask, xm,ym,radm, &v);
    }
    else {
        double rx = radm;
        double rx2 = rx * rx;
        double ry = rx * md.m_verticalAxis/md.diameter;
        double ry2 = ry * ry;
        for (int y = 0; y < height; ++y){
            for (int x = 0; x < width; ++x){

                if (fabs(x -xm) > rx || fabs(y -ym) > ry)
                    continue;
                double v = pow(x - xm, 2)/rx2 + pow(y - ym, 2)/ry2;
                if (v <= 1)
                    mask.at<uchar>(y,x) = 255;
            }
        }
    }

    if (rado > 0 && useInsideCircle) {
        uchar color = 0;
        if(wf->m_inside.isValid()){
            double cx = wf->m_inside.m_center.x();
            double cy = wf->m_inside.m_center.y();
            fillCircle(mask, cx, cy, rado, &color);
        }
        else{
            // inside circle is not always defined. So we use outside circle coordinates.
            fillCircle(mask, xm, ym, rado, &color);
        }
    }

    // expand the region by 10%
    if (wf->regions.size() > 0 && useInsideCircle && wf->regions_have_been_expanded == false){
        wf->regions_have_been_expanded = true; // prevents us from expanding the same regions more than once
        for (int n = 0; n < wf->regions.size(); ++ n){
            int xavg = 0;
            int yavg = 0;
            for (unsigned int i = 0; i < wf->regions[n].size(); ++i){
                xavg += wf->regions[n][i].x;
                yavg += wf->regions[n][i].y;
            }
            xavg /= wf->regions[n].size();
            yavg /= wf->regions[n].size();
            // find the closest point to the center
            double shortest = 99999;
            for (unsigned int i = 0; i < wf->regions[n].size(); ++i){
                int delx = wf->regions[n][i].x - xavg;
                int dely = wf->regions[n][i].y - yavg;
                double del = sqrt(delx * delx + dely * dely);
                if (del < shortest){
                    shortest = del;
                }
            }
            double scale = 1.1 * (shortest+2)/shortest;
            for (unsigned int i = 0; i < wf->regions[n].size(); ++i){
                wf->regions[n][i].x = scale * (wf->regions[n][i].x - xavg) + xavg;
                wf->regions[n][i].y = scale * (wf->regions[n][i].y - yavg) + yavg;
                if (wf->regions[n][i].x < 0)wf->regions[n][i].x=0;
                if (wf->regions[n][i].x >= width)wf->regions[n][i].x=width-1;
                if (wf->regions[n][i].y < 0)wf->regions[n][i].y=0;
                if (wf->regions[n][i].y >= height)wf->regions[n][i].y=height-1;
            }
        }

        DrawPoly(mask, wf->regions);

    }
    wf->mask = mask.clone();
    wf->workMask = mask.clone();
    //int s = wf->workMask.size[0];
    //cv::circle(wf->workMask, Point(s/2,s), s/4, cv::Scalar(0,0,0), -1);
    //line(wf->workMask, Point(s/2, 0), Point(s/2,s),cv::Scalar(0,0,0), 10);
   // line(wf->workMask, Point(0, s/2), Point(s,s/2),cv::Scalar(0,0,0), 10);
    //line(wf->workMask, Point(0, 0), Point(s,s),cv::Scalar(0,0,0), 10);


    // add central obstruction (not to be confused with a hole in the mirror - this comes from mirror configuration)
    double r = md.obs * (2. * radm)/md.diameter;
    r/= 2.;
    if (r > 0){

        cv::Mat m = wf->workMask;
        circle(m,cv::Point((m.cols-1)/2,(m.cols-1)/2),r, cv::Scalar(0),-1);
    }

    // with annular Zernikes the map, RMS and Strehl are only of the annulus, the
    // working area: the ring between the hole and the annulus has no nulled data
    // (null_unwrapped leaves it 0) and was counted as zeros.  Like the obstruction
    // above, only the work mask: the data mask stays the whole mirror.
    if (useInsideCircle)
        cutToWorkingArea(wf->workMask, *wf);

    if (Settings2::showMask())
        showData("surface manager mask",mask);

}
void SurfaceManager::wftNameChanged(int ndx, const QString &name){
    m_wavefronts[ndx]->name = name;

}

void SurfaceManager::sendSurface(wavefront* wf){
//qDebug() << "sending surface" << wf->name;
    emit currentNdxChanged(m_currentNdx);
    computeMetrics(wf);

    m_contourView->setSurface(wf);
    m_profilePlot->setSurface(wf);
    m_SurfaceGraph->setSurface(wf);
    m_simView->setSurface(wf);
    foucaultView::get_Instance()->setSurface(wf);
    updateBlurText();

    QFile fn(wf->name);
    QFileInfo fileInfo(fn.fileName());
    QString filename(fileInfo.fileName());
    ((MainWindow*)(parent()))->setWindowTitle(filename);
}
void SurfaceManager::ObstructionChanged(){
    if (m_wavefronts.size() > 0)
    outsideMaskValue(outsideOffset);// use this function to trigger the mask making and recomputing.
}

void SurfaceManager::centerMaskValue(int val){
    insideOffset = val;
    wavefront *wf = m_wavefronts[m_currentNdx];
    double mmPerPixel = wf->diameter/(2 *(wf->m_outside.m_radius-1));
    m_surfaceTools->m_centerMaskLabel->setText(QString("%1 mm").arg(mmPerPixel* val, 6, 'f', 2));
    makeMask(wf);
    wf->dirtyZerns = true;
    wf->wasSmoothed = false;
    //emit generateSurfacefromWavefront(m_currentNdx, this);
    m_waveFrontTimer->start(500);

}

void SurfaceManager::outsideMaskValue(int val){
    outsideOffset = val;
    wavefront *wf = m_wavefronts[m_currentNdx];
    double mmPerPixel = wf->diameter/(2 * (wf->m_outside.m_radius));
    m_surfaceTools->m_edgeMaskLabel->setText(QString("%1 mm").arg(mmPerPixel* val, 6, 'f', 2));
    makeMask(wf);
    wf->dirtyZerns = true;
    wf->wasSmoothed = false;
    //emit generateSurfacefromWavefront(m_currentNdx, this);
    m_waveFrontTimer->start(500);

}
void SurfaceManager::useDemoWaveFront(){
    int wx = 640;
    int wy = wx;
    double rad = (double)(wx-1)/2.;
    double xcen = rad,ycen = rad;
    double rho;
    mirrorDlg *md = mirrorDlg::get_Instance();
    cv::Mat result = cv::Mat::zeros(wx,wx, numType);
    for (int i = 0; i <  wx; ++i)
    {
        double x1 = (double)(i - (xcen)) / rad;
        for (int j = 0; j < wy; ++j)
        {
            double y1 = (double)(j - (ycen )) /rad;
            rho = sqrt(x1 * x1 + y1 * y1);
            double theta = atan2(y1,x1);
            zernikePolar zpolar(rho, theta, 10);

            if (rho <= 1.)
            {
                double S1 = md->z8 * -.9 * zpolar.zernike(8) + .02* zpolar.zernike(9);

                result.at<double>(j,i) = S1;
            }
            else
            {
                result.at<double>(j,i) = 0 ;
            }
        }
    }




    createWaveFrontFromPhaseMap(result,
                              CircleOutline(QPointF(xcen,ycen),rad),
                              CircleOutline(QPointF(0,0),0),
                              QString("Demo"), WavefrontOrigin::Demo);
}

void SurfaceManager::waveFrontClickedSlot(int ndx)
{

    m_currentNdx = ndx;
    QString msg = QString(" %1x%2 ").arg(m_wavefronts[ndx]->data.cols).arg(m_wavefronts[ndx]->data.rows);
    ((MainWindow*)parent())->statusBar()->showMessage(msg);
    sendSurface(m_wavefronts[ndx]);
}
void SurfaceManager::deleteWaveFronts(QList<int> list){

    QApplication::setOverrideCursor(Qt::WaitCursor);
    foreach(int ndx, list ){
        m_currentNdx = ndx;

        deleteCurrent();
    }
    QApplication::restoreOverrideCursor();
}

void SurfaceManager::wavefrontDClicked(const QString & name){
    for (int i = 0; i < m_wavefronts.size(); ++i){
        if (m_wavefronts[i]->name.endsWith(name)){ //TODO JST 2023/09/11 this does not work on some name combinations. To be fixed
            m_currentNdx = i;
            sendSurface(m_wavefronts[i]);
            break;
        }
    }
}

double SurfaceManager::getGaussBlurOfSelectedWavefronts(){
    // returns:
    // blur value if all selected wavefronts are the same blur value
    // 0 if all wavefronts have gauss blur disabled
    // -1 different wavefronts have different amounts of blur
    // -2 if nothing selected
    QList<int> doThese =  m_surfaceTools->SelectedWaveFronts();
    double blur = -2;
    foreach(int ndx , doThese){
        wavefront * wf = m_wavefronts[ndx];
        double val = (wf->gbEnabled ? wf->gbValue : 0);
        if (blur < 0) {
            blur = val;
            continue;
        }
        if (blur != val)
            return -1;
    }
    return blur;
}

void SurfaceManager::updateBlurText(){
    if (m_surfaceTools == nullptr)
        return;

    double blur = getGaussBlurOfSelectedWavefronts();
    if (blur == -2) // nothing selected
        m_surfaceTools->setGaussianStateText("");
    else if (blur == -1) // mixed
        m_surfaceTools->setGaussianStateText("Multiple Blur Amounts");
    else if (blur == 0) // Gaussian blur disabled
        m_surfaceTools->setGaussianStateText("Currently No Blurring");
    else
        m_surfaceTools->setGaussianStateText("Current Gaussian Blur "+QString("%1").arg(blur, 5, 'f', 1)+" %");
}

void SurfaceManager::surfaceSmoothGBValue(double value){

    QSettings settings;
    settings.setValue("GBValue", (int)(value));
    m_gbValue = value;
    if (m_wavefronts.size() > 0) {
        m_wavefronts[m_currentNdx]->gbValue = value;
    }
    mirrorDlg *md = mirrorDlg::get_Instance();

    m_surfaceTools->setBlurText(QString("%1 mm").arg( .01 * value * md->diameter, 6, 'f', 2));
    if (m_wavefronts.size() == 0)
        return;

    m_wavefronts[m_currentNdx]->GBSmoothingValue = 0;
    //emit generateSurfacefromWavefront(m_currentNdx, this);

    m_waveFrontTimer->start(500);

}
void SurfaceManager::surfaceSmoothGBEnabled(bool b){

    m_GB_enabled = b;
    if (m_wavefronts.size() > 0) {
        m_wavefronts[m_currentNdx]->gbEnabled = b;
    }

    QSettings settings;
    settings.setValue("GBlur", m_GB_enabled);
    double rad = 320.;

    if (m_wavefronts.size() != 0)
        rad = m_wavefronts[m_currentNdx]->m_outside.m_radius-1;

    mirrorDlg *md = ((MainWindow*)parent())->m_mirrorDlg;
    double mmPerPixel = md->diameter/(2 * rad);
    m_surfaceTools->setBlurText(QString("%1 mm").arg(m_gbValue* mmPerPixel, 6, 'f', 2));
    if (m_wavefronts.size() == 0)
        return;
    //emit generateSurfacefromWavefront(m_currentNdx, this);
    m_waveFrontTimer->start(500);
}

void SurfaceManager::computeMetrics(wavefront *wf){
    mirrorDlg *md = mirrorDlg::get_Instance();
    cv::Scalar mean,std;
    cv::meanStdDev(wf->workData,mean,std,wf->workMask);
    wf->mean = mean.val[0] * md->lambda/outputLambda;
    wf->std = std.val[0]* md->lambda/outputLambda;

    double mmin;
    double mmax;

    minMaxIdx(wf->workData, &mmin,&mmax);

    wf->min = mmin * md->lambda/outputLambda;
    wf->max = mmax * md->lambda/outputLambda;

    // let zernTableModel know state of currently selected wavefronts zernike state (which were checked/unchecked/both)
    QList<int> doThese =  m_surfaceTools->SelectedWaveFronts();
    bool bFirst=true;
    foreach(int ndx , doThese){
        wavefront * each_wf = m_wavefronts[ndx];
        if (bFirst) {
            ((MainWindow*)parent())->zernTablemodel->setAppliedEnables(&each_wf->zernEnablesApplied);
            bFirst = false;
        } else {
            ((MainWindow*)parent())->zernTablemodel->addAppliedEnables(&each_wf->zernEnablesApplied);
        }
    }




    ((MainWindow*)(parent()))->zernTablemodel->setValues(wf->InputZerns, !wf->useSANull);
    ((MainWindow*)parent())-> zernTablemodel->update();
    ((MainWindow*)(parent()))->updateMetrics(*wf);

}
void SurfaceManager::defocusSetup(){
    wavefront *wf = m_wavefronts[m_currentNdx];

    m_profilePlot->setDefocusWaveFront(wf->workData);
}

void SurfaceManager::defocusChanged(){
    zernikeProcess &zp = *zernikeProcess::get_Instance();
    zp.m_bDontProcessEvents=true;

    double val = m_surfaceTools->m_defocus;
    //if (!m_surfaceTools->m_useDefocus)
        //val = 0.;

    wavefront *wf = m_wavefronts[m_currentNdx];
    wf->dirtyZerns = true;
    wf->wasSmoothed = false;
    bool old_ignore = m_ignoreInverse;
    m_ignoreInverse = true;
    generateSurfacefromWavefront(wf);
    m_ignoreInverse = old_ignore;
    m_profilePlot->setDefocusValue(val);
    m_waveFrontTimer->start(2000);
    zp.m_bDontProcessEvents=false;

}

void SurfaceManager::computeZerns()
{
    QList<int> doThese =  m_surfaceTools->SelectedWaveFronts();
    workToDo = doThese.size();
    mirrorDlg &md = *mirrorDlg::get_Instance();
    foreach(int ndx , doThese){
        wavefront &wf = *m_wavefronts[ndx];
        wf.diameter = md.diameter;
        wf.roc = md.roc;
        wf.lambda = md.lambda;
    }

    m_waveFrontTimer->start(500);
}

void SurfaceManager::writeWavefront(const QString &fname, wavefront *wf, bool saveNulled){
        std::ofstream file((fname.toStdString().c_str()));

        if (!file.is_open()) {
            QMessageBox::warning(0, tr("Write wave front"),
                                 tr("Cannot write file %1: ")
                                 .arg(fname));
            return;
        }
        file << wf->data.cols << std::endl << wf->data.rows << std::endl;
        for (int row = wf->data.rows - 1; row >=0; --row){
            for (int col = 0; col < wf->data.cols ; ++col){
                if (saveNulled)
                    file << wf->workData(row,col) << '\n';
                else {
                    file << wf->data(row,col) << '\n';

                }
            }
        }
        int offsetOutside = 0;
        QSettings set;
        if (set.value("applyOffsets", false).toBool()){
            offsetOutside = outsideOffset;
        }

        // Noise estimate of a rotation average.  Written before the outline so
        // the lines every reader looks for stay at the very end of the file.
        // Readers that do not know these keys skip them.
        const RotationNoise &rn = wf->rotationNoise;
        if (rn.valid){
            file << "rotation_noise N " << rn.n << " SIGMA_NM " << rn.sigmaNm
                 << " FLOOR_NM " << rn.floorNm << " RMS_NM " << rn.rmsNm
                 << " REMOVED " << (rn.removed.isEmpty() ? std::string("-") : rn.removed.toStdString())
                 << " DROPPED " << (rn.dropped.isEmpty() ? std::string("-") : rn.dropped.toStdString())
                 << " SMOOTH " << rn.smoothOrder
                 << std::endl;
            for (size_t i = 0; i < rn.angles.size() && i < rn.residualNm.size() && i < rn.deviating.size(); ++i)
                file << "rotation_residual " << rn.angles[i] << " " << rn.residualNm[i]
                     << " " << (rn.deviating[i] ? 1 : 0) << std::endl;
            // smoothing tables, entries "setting:sigma:rms"
            file << "rotation_blur";
            for (size_t i = 0; i < rn.blurPct.size() && i < rn.blurSigmaNm.size() && i < rn.blurRmsNm.size(); ++i)
                file << " " << rn.blurPct[i] << ":" << rn.blurSigmaNm[i] << ":" << rn.blurRmsNm[i];
            file << std::endl;
            file << "rotation_zernike";
            for (size_t i = 0; i < rn.zernOrder.size() && i < rn.zernSigmaNm.size() && i < rn.zernRmsNm.size(); ++i)
                file << " " << rn.zernOrder[i] << ":" << rn.zernSigmaNm[i] << ":" << rn.zernRmsNm[i];
            file << std::endl;
        }

        // Test stand removal record ("ARStand ..." lines, docs/wft-stand-info.md).
        // Also before the outline; old readers skip lines they do not know.
        for (const QString &s : wf->standInfo)
            file << s.toUtf8().constData() << std::endl;

        file << "outside ellipse " <<
                       wf->m_outside.m_center.x()
             << " " << wf->m_outside.m_center.y()
             << " " << wf->m_outside.m_radius + offsetOutside
             << " "  << wf->m_outside.m_radius << std:: endl;


        if (wf->m_inside.m_radius > 0){
            file << "obstruction ellipse " << wf->m_inside.m_center.x()
             << " " << wf->m_inside.m_center.y()
             << " " << wf->m_inside.m_radius + ((set.value("applyOffsets", false).toBool()) ? insideOffset: 0)
             << " " << wf->m_inside.m_radius << std:: endl;
        }

        file << "DIAM " << wf->diameter << std::endl;
        file << "ROC " << wf->roc << std::endl;
        file << "Lambda " << wf->lambda << std::endl;
        if (!wf->useSANull){
            file << "Do Not use null" <<  1 << std::endl;
        }
        mirrorDlg &md = *mirrorDlg::get_Instance();
        // AR: the analysis settings of the mirror, so that loading the file
        // can tell an annular mirror from a full one.  Old readers skip them.
        file << "annular_zernikes " << (md.m_useAnnular ? 1 : 0)
             << " " << md.m_annularObsPercent << std::endl;
        file << "edge_mask " << (md.m_aperatureReductionEnabled ? 1 : 0)
             << " " << md.aperatureReduction << std::endl;
        if (md.isEllipse()){
            file << "ellipse_vertical_axis " << md.m_verticalAxis;
        }
}

void SurfaceManager::SaveWavefronts(bool saveNulled){
    QApplication::setOverrideCursor(Qt::WaitCursor);
    QList<int> list = m_surfaceTools->SelectedWaveFronts();
    if (list.size() <= 1 && m_wavefronts.size() > 0) {
        QSettings settings;
        QString lastPath = settings.value("lastPath","").toString();
        QString fileName = m_wavefronts[m_currentNdx]->name;
        QFileInfo fileinfo(fileName);
        QString file = fileinfo.baseName();
        fileName = QFileDialog::getSaveFileName(0,
             tr("Write wave font file"), lastPath + "/" + file,
             tr("wft (*.wft)"));
        if (fileName.isEmpty()){
            QApplication::restoreOverrideCursor();
            return;
        }
        if (QFileInfo(fileName).suffix().isEmpty()) { fileName.append(".wft"); }
        QString lastDir = QFileInfo(fileName).absoluteDir().path();
        settings.setValue("lastPath", lastDir);
        writeWavefront(fileName, m_wavefronts[m_currentNdx], saveNulled);

    }
    else if (list.size() > 1){
        QSettings settings;
        QString path = settings.value("lastPath").toString();

        QFile fn(path);

        QString dir = QFileDialog::getExistingDirectory(0, tr("Open Directory")
                                                        ,path,
                                                        QFileDialog::ShowDirsOnly
                                                        | QFileDialog::DontResolveSymlinks);
        if (dir == ""){
            QApplication::restoreOverrideCursor();
            return;
        }
        // find last file in dir

        QProgressDialog progress("Saving wavefront files", "Cancel", 0, list.size(), 0);
        progress.setWindowModality(Qt::WindowModal);
        progress.setValue(0);
        for (int i = 0; i < list.size(); ++i){
            progress.setValue(i+1);

            wavefront *wf = m_wavefronts[list[i]];
            progress.setLabelText(wf->name);

            QString fname = wf->name;
            QStringList fnparts = fname.split("/");
            if (fnparts.size() > 1)
                fname = fnparts[fnparts.size()-1];
            if (QFileInfo(fname).suffix().isEmpty()) { fname.append(".wft");}
            QString fullPath = dir + QDir::separator() + fname;
            QFileInfo info;
            // check if file exists and if yes: Is it really a file and no directory?
            if (info.exists(fullPath)) {
                if (QMessageBox::question(0,"file alread exists", fullPath +" already exists. Do you want to overwrite it?") ==
                        QMessageBox::No)
                    continue;

            }
            qApp->processEvents();
            writeWavefront(fullPath, wf, saveNulled);

        }

        settings.setValue("lastPath", dir);
    }
    QApplication::restoreOverrideCursor();
}
// The "Demo" wave front is only a placeholder shown while the list is empty.  It went away
// only when it was the current row 0, so it could stay at the top of the list above the
// real wave fronts.  Take it out (whatever row it is in) before a real one is added.
// Not with deleteCurrent(): on an empty list that would make a new Demo.
void SurfaceManager::removeDemoWaveFronts(){
    for (int i = m_wavefronts.size() - 1; i >= 0; --i){
        if (m_wavefronts[i]->m_origin != WavefrontOrigin::Demo)
            continue;
        emit deleteWavefront(i);
        delete m_wavefronts[i];
        m_wavefronts.removeAt(i);
        if (m_currentNdx >= i && m_currentNdx > 0)
            --m_currentNdx;
    }
}
void SurfaceManager::createWaveFrontFromPhaseMap(cv::Mat phase, CircleOutline outside,
                                               CircleOutline center,
                                               const QString &name, WavefrontOrigin origin,
                                               QVector<std::vector<cv::Point> > polyArea){

    wavefront *wf;

    int newrows = Settings2::getInstance()->m_general->wavefrontSize();
    if (Settings2::getInstance()->m_general->shouldDownsize() && ( phase.rows > newrows)){
        double scaleFactor = (double)newrows/double(phase.rows);
        cv::resize(phase,phase, cv::Size(newrows,newrows), 0, 0,cv::INTER_AREA);
        outside.scale(scaleFactor);
        center.scale(scaleFactor);

        for (int n = 0; n < polyArea.size(); ++n){
            for (unsigned int i = 0; i < polyArea[n].size(); ++i){
                int x = round((polyArea[n][i].x) * scaleFactor);
                int y = round((polyArea[n][i].y) * scaleFactor);
                polyArea[n][i].x = x;
                polyArea[n][i].y = y;
            }
        }

    }

    if (origin != WavefrontOrigin::Demo)
        removeDemoWaveFronts();
    {
        wf = new wavefront();
        m_wavefronts << wf;

        wf->name = name;

        m_surfaceTools->addWaveFront(wf->name);
        m_currentNdx = m_wavefronts.size()-1;
        m_surfaceTools->select(m_currentNdx);
    }
    wf->m_origin = origin;
    wf->m_outside = outside;
    wf->m_inside = center;
    wf->data = phase;
    mirrorDlg *md = mirrorDlg::get_Instance();
    wf->diameter = md->diameter;
    wf->lambda = md->lambda;
    wf->roc = md->roc;
    wf->zernEnablesApplied = zernEnables;
    wf->gbEnabled = m_GB_enabled;
    wf->gbValue = m_gbValue;
    wf->dirtyZerns = true;
    wf->wasSmoothed = false;
    wf->regions = polyArea;
    m_currentNdx = m_wavefronts.size()-1;

    makeMask(m_currentNdx);
    //qDebug() << "surface manager create wave front from phasee map calling generate surface from wave front";
    generateSurfacefromWavefront(m_currentNdx);

    //loadComplete();
    m_surfaceTools->select(m_currentNdx);
    emit showTab(2);
}

// Asks whether the config should take a value of a loaded wavefront; "Yes to
// All" / "No to All" are remembered in state until initWaveFrontLoad().
static bool askConfigMatch(const QString &message, configRESPONSE &state){
    if (state == YES)
        return true;
    if (state == NO)
        return false;
    int resp = QMessageBox(QMessageBox::Information, "config", message,
                           QMessageBox::Yes | QMessageBox::No |
                           QMessageBox::YesToAll | QMessageBox::NoToAll).exec();
    if (resp == QMessageBox::YesToAll)
        state = YES;
    else if (resp == QMessageBox::NoToAll)
        state = NO;
    return resp == QMessageBox::Yes || resp == QMessageBox::YesToAll;
}

wavefront * SurfaceManager::readWaveFront(const QString &fileName){
    mirrorDlg *md = mirrorDlg::get_Instance();
    double xm,ym,radm;
    double  roc = md->roc,
            lambda = md->lambda,
            diam = md->diameter;

    double xo, yo, rado;
    // AR: analysis settings stored in the .wft (absent in older files)
    bool isWft = false;
    bool hasAnnularLine = false, fileAnnular = false;
    double fileAnnularPct = 0.;
    bool hasEdgeMaskLine = false, fileEdgeMask = false;
    double fileEdgeMaskMm = 0.;
    wavefront *wf = new wavefront();
    wf->m_origin = WavefrontOrigin::File;
    wf->sourceFolder = QFileInfo(fileName).absolutePath();
    rado=0;

    if (fileName.endsWith(".npz",Qt::CaseInsensitive)){
        //
        // code to read npz file (WavefrontPro file)
        //
        double reference_wavelength=550; // wavefrontPro scales and stores the wavefront to a 550nm wavelength, not laser wavelengths (like DFTF does)
        double obsc=0;
        bool bAlreadyNulled=false;
        cnpy::npz_t npz_data = cnpy::npz_load(fileName.toStdString());
        spdlog::get("logger")->info("npz file contents");
        bool bWavefrontLoaded = false;
        for (const auto& element : npz_data) {
            cnpy::NpyArray e = element.second;
            if (element.first == "null" && e.word_size != 0)
                bAlreadyNulled=true;  //wfpro already nulled this wavefront
            if (e.shape.size() == 0 && e.num_vals == 1 && (e.word_size==8 || e.word_size==4)) {
                double temp;
                double * dval = &temp; // dval points to temp if it's an integer (32bit number)

                if (e.word_size==4)
                    temp = *(e.data<int32_t>()); // the number is a 32bit integer
                else
                    dval = e.data<double>(); // the number is a 64bit double

                spdlog::get("logger")->info("{} size {}  word size {} num_vals {} val: {}", element.first, e.shape.size(), e.word_size, e.num_vals, *dval);
                if (element.first == "dia")
                    diam = *dval;
                else if (element.first == "roc")
                    roc = *dval;
                //else if (element.first == "conic")
                //    double conic = *dval;   conic is ignored so no need to read it from the npz file
                else if (element.first == "ref_wvl")
                    reference_wavelength= *dval;
                else if (element.first == "laser_wvl")
                    lambda = *dval;
                else if (element.first == "obsc")
                    obsc = *dval;
                else if (element.first == "null" && std::isnan(*dval) == false)
                    bAlreadyNulled = true;  //wfpro already nulled this wavefront

            }
            else if (e.shape.size() == 0 && e.num_vals == 1 && e.word_size==1) {
                unsigned char * ucval = e.data<unsigned char>();
                spdlog::get("logger")->info("{} size {}  word size {} num_vals {} val: {}", element.first, e.shape.size(), e.word_size, e.num_vals, *ucval);
            }
            else {
                spdlog::get("logger")->info("{} size {}  word size {} num_vals {}", element.first, e.shape.size(), e.word_size, e.num_vals);
                if (element.first == "wf") {
                    if (e.shape.size() != 2 || e.word_size != 8) {
                        delete wf;
                        QString b = "Can not read file " + fileName + ". Wavefront not as expected (expected 2 dimensional array of doubles)";
                        QMessageBox::warning(NULL, tr("Read Wavefront File"),b);
                        return nullptr; // error - was expecting 2 dimensional array of doubles
                    }

                    int width = e.shape[0];
                    int height = e.shape[1];
                    cv::Mat data(height,width, numType,0.);
                    for (int y=0;y<height;y++) {
                        for (int x=0;x<width;x++) {
                            double temp = e.data<double>()[y*width+x];
                            if (std::isnan(temp))
                                temp=0;
                            data.at<double>(height-y-1,x) = temp;
                        }
                    }
                    wf->data = data;
                    if (bAlreadyNulled)
                        wf->useSANull = false; // wavefront pro already nulled the data
                    bWavefrontLoaded = true;
                    radm=width/2.0 - 0.5;
                    xm=radm;
                    ym=radm;
                    xo=radm;
                    yo=radm;
                    if (obsc!=0) {
                        rado=obsc; // TODO: osbc may be in mm?  Or it may be in pixels.  It may be a radius or it may be a diameter.
                    }


                }
            }
        }
        if (bWavefrontLoaded == false) {
            delete wf;
            QString b = "Can not read file " + fileName + ". Wavefront not found";
            QMessageBox::warning(NULL, tr("Read Wavefront File"),b);
            return nullptr; // error - no wavefront found in npz file
        }
        //
        // Regarding this following line of code. wfpro stores the data with respect to the reference wavelength (typically 550nm).  But
        // DFTF stores the data with respect to the laser wavelength. So we need to scale the data so DFTF is happy.  Both of these values
        // (reference_wavelength, lambda) whould always be in the npz file although an early version of wfpro didn't store the laser wavlenth
        // there so we use the laser wavelength from the mirror dialog as a default
        //
        wf->data = wf->data * (reference_wavelength / lambda);

    }
    else {
        std::ifstream file(fileName.toStdString().c_str());
        if (!file) {
            QString b = "Can not read file " + fileName + " " +strerror(errno);
            QMessageBox::warning(NULL, tr("Read Wavefront File"),b);
            delete wf;
            return 0;
        }
        spdlog::get("logger")->trace("readWaveFront() step 1");
        isWft = true;
        double width;
        double height;
        file >> width;
        file >> height;
        cv::Mat data(height,width, numType,0.);
        spdlog::get("logger")->trace("readWaveFront() width {} height {}", width, height);

        for( size_t y = 0; y < height; y++ ) {
            for( size_t x = 0; x < width; x++ ) {
                file >> data.at<double>(height - y-1,x);
                //data.at<double>(height - y - 1, x) += dist(generator);
            }
        }
        spdlog::get("logger")->trace("readWaveFront() step 2");

        std::string line;
        QString l;

        xm = (width-1)/2.;
        ym = (height-1)/2.,
        radm = cv::min(xm,ym)-2;
        xo = width/2.;
        yo = height/2.;
        rado = 0;

        std::string dummy;
        while (getline(file, line)) {
            l = QString::fromStdString(line);
            std::istringstream iss(line);
            if (l.startsWith("outside")) {
                QStringList sl = l.split(" ");
                xm = sl[2].toDouble();
                radm = sl[4].toDouble();
                ym = sl[3].toDouble();
                continue;
            }
            if (l.startsWith("DIAM")){
                iss >> dummy >> diam;
                continue;
            }
            if (l.startsWith("ROC")){
                iss >> dummy >> roc;
                continue;
            }
            if (l.startsWith("Lambda")){
                iss >> dummy >> lambda;
                continue;
            }
            if (l.startsWith("obstruction")){
                iss >> dummy >> dummy >> xo >> yo >> rado;
                continue;
            }
            if (l.startsWith("ellipse_vertical_axis")){
                md->m_outlineShape = ELLIPSE;
                iss >> dummy >> md->m_verticalAxis;
            }
            if (l.startsWith("Do Not use null") || l.startsWith("nulled") ){
                wf->useSANull = false;
            }
            if (l.startsWith("annular_zernikes ")){
                int on = 0;
                iss >> dummy >> on >> fileAnnularPct;
                hasAnnularLine = !iss.fail();
                fileAnnular = on != 0;
                continue;
            }
            if (l.startsWith("edge_mask ")){
                int on = 0;
                iss >> dummy >> on >> fileEdgeMaskMm;
                hasEdgeMaskLine = !iss.fail();
                fileEdgeMask = on != 0;
                continue;
            }
            if (l.startsWith("ARStand ")){
                // kept as is so that saving the wavefront again keeps it
                wf->standInfo << QString::fromUtf8(line.c_str()).trimmed();
                continue;
            }
            if (l.startsWith("rotation_noise")){
                QStringList sl = l.split(" ", Qt::SkipEmptyParts);
                RotationNoise &rn = wf->rotationNoise;
                for (int k = 1; k + 1 < sl.size(); k += 2){
                    const QString &key = sl[k];
                    const QString &val = sl[k + 1];
                    if (key == "N") rn.n = val.toInt();
                    else if (key == "SIGMA_NM") rn.sigmaNm = val.toDouble();
                    else if (key == "FLOOR_NM") rn.floorNm = val.toDouble();
                    else if (key == "RMS_NM") rn.rmsNm = val.toDouble();
                    else if (key == "REMOVED") rn.removed = (val == "-") ? QString() : val;
                    else if (key == "DROPPED") rn.dropped = (val == "-") ? QString() : val;
                    else if (key == "SMOOTH") rn.smoothOrder = val.toInt();
                }
                rn.valid = rn.n >= 4 && rn.sigmaNm > 0.;
                continue;
            }
            if (l.startsWith("rotation_residual")){
                QStringList sl = l.split(" ", Qt::SkipEmptyParts);
                if (sl.size() >= 4){
                    wf->rotationNoise.angles.push_back(sl[1].toDouble());
                    wf->rotationNoise.residualNm.push_back(sl[2].toDouble());
                    wf->rotationNoise.deviating.push_back(sl[3].toInt() != 0);
                }
                continue;
            }
            if (l.startsWith("rotation_blur") || l.startsWith("rotation_zernike")){
                RotationNoise &rn = wf->rotationNoise;
                const bool blur = l.startsWith("rotation_blur");
                QStringList sl = l.split(" ", Qt::SkipEmptyParts);
                for (int k = 1; k < sl.size(); ++k){
                    QStringList e = sl[k].split(":");
                    if (e.size() != 3)
                        continue;
                    if (blur){
                        rn.blurPct.push_back(e[0].toDouble());
                        rn.blurSigmaNm.push_back(e[1].toDouble());
                        rn.blurRmsNm.push_back(e[2].toDouble());
                    }
                    else {
                        rn.zernOrder.push_back(e[0].toInt());
                        rn.zernSigmaNm.push_back(e[1].toDouble());
                        rn.zernRmsNm.push_back(e[2].toDouble());
                    }
                }
                continue;
            }
        }
        wf->data= data;
    }

    wf->m_outside = CircleOutline(QPointF(xm,ym), radm);
    if (rado == 0){
        xo = xm;
        yo = ym;
    }
    if (md->isEllipse()){
        wf->m_outside = CircleOutline(QPointF(xm,ym), xm -2);
    }
    wf->m_inside = CircleOutline(QPointF(xo,yo), rado);

    if (lambda != md->lambda){
        int resp = QMessageBox::No;
        if (lambdResp == ASK){
            QString message("The interferogram wavelength (");
            message += QString("%1").arg( lambda, 6, 'f', 3) +
                    ") Of the wavefront does not match the config value of " + QString("%1\n").arg(md->lambda, 6, 'f', 3) +
                    "Do you want to make the config match?";


            resp = QMessageBox(QMessageBox::Information,"config",message,QMessageBox::Yes|QMessageBox::No |
                                 QMessageBox::YesToAll | QMessageBox::NoToAll).exec();

            switch (resp){
                case QMessageBox::YesToAll:
                        lambdResp = YES;
                break;
                case QMessageBox::NoToAll:
                    lambdResp = NO;
                    break;
            }
        }

        if ( lambdResp == YES || resp == QMessageBox::Yes){
            md->newLambda(QString::number(lambda));
        }
    }

    if (roundl(diam * 10) != roundl(md->diameter* 10))
    {
        QString message("The mirror diameter (");
        message += QString("%1").arg(diam, 6, 'f', 3) +
                ") Of the wavefront does not match the config value of " + QString("%1\n").arg(md->diameter, 6, 'f', 3) +
                "Do you want to make the config match?";
        int resp = QMessageBox::No;
        if (diamResp == ASK){
            resp = QMessageBox(QMessageBox::Information,"config", message,QMessageBox::Yes|QMessageBox::No |
                                 QMessageBox::YesToAll | QMessageBox::NoToAll).exec();

            switch (resp){
                case QMessageBox::YesToAll:
                        diamResp = YES;
                break;
            case QMessageBox::NoToAll:
                diamResp = NO;
                break;
            }
        }
        if (diamResp == YES || resp == QMessageBox::Yes){
            emit diameterChanged(diam);
        }
        else {
            diam = md->diameter;
        }

    }

    if (roundl(roc * 10.) != roundl(md->roc * 10.))
    {
        QString message("The mirror roc (");
        message += QString("%1").arg(roc, 6, 'f', 3) +
                ") Of the wavefront does not match the config value of " + QString("%1\n").arg(md->roc, 6, 'f', 3) +
                "Do you want to make the config match?";
        //qDebug() << message;
        int resp = QMessageBox::No;
        if (rocResp == ASK){
            resp = QMessageBox(QMessageBox::Information,"config",message,QMessageBox::Yes|QMessageBox::No |
                                 QMessageBox::YesToAll | QMessageBox::NoToAll).exec();

            switch (resp){
                case QMessageBox::YesToAll:
                        rocResp = YES;
                break;
            case QMessageBox::NoToAll:
                rocResp = NO;
                break;
            }
        }
        if (rocResp == YES || resp == QMessageBox::Yes){
            emit rocChanged(roc);
        }
        else {
            roc = md->roc;

        }
    }

    // AR: annular Zernikes and the edge mask are analysis settings of the
    // config, not of the wavefront; after an annular mirror they stayed on
    // for a full one (and the other way round) without a word.
    auto annularText = [](bool on, double pct){
        return on ? QString("on, %1% center hole").arg(100. * pct, 0, 'f', 2)
                  : QString("off");
    };
    auto edgeMaskText = [](bool on, double mmVal){
        return on ? QString("on, %1 mm").arg(mmVal, 0, 'f', 2) : QString("off");
    };
    if (hasAnnularLine){
        bool differs = fileAnnular != md->m_useAnnular ||
                (fileAnnular && std::abs(fileAnnularPct - md->m_annularObsPercent) > 0.0005);
        if (differs){
            QString message = "Annular Zernike values of the wavefront (" +
                    annularText(fileAnnular, fileAnnularPct) +
                    ") do not match the config (" +
                    annularText(md->m_useAnnular, md->m_annularObsPercent) +
                    ").\nDo you want to make the config match?";
            if (askConfigMatch(message, annulResp))
                md->setAnnularFromWavefront(fileAnnular, fileAnnularPct);
        }
    }
    else if (isWft && rado == 0 && md->m_useAnnular){
        // older file: no center hole means a full mirror
        QString message = "The wavefront has no center hole, but the config uses annular Zernike values (" +
                annularText(true, md->m_annularObsPercent) +
                ").\nDo you want to turn annular Zernike values off?";
        if (askConfigMatch(message, annulResp))
            md->setAnnularFromWavefront(false, md->m_annularObsPercent);
    }
    if (hasEdgeMaskLine){
        bool differs = fileEdgeMask != md->m_aperatureReductionEnabled ||
                (fileEdgeMask && std::abs(fileEdgeMaskMm - md->aperatureReduction) > 0.005);
        if (differs){
            QString message = "The edge mask (reduce aperture) of the wavefront (" +
                    edgeMaskText(fileEdgeMask, fileEdgeMaskMm) +
                    ") does not match the config (" +
                    edgeMaskText(md->m_aperatureReductionEnabled, md->aperatureReduction) +
                    ").\nDo you want to make the config match?";
            if (askConfigMatch(message, edgeResp))
                md->setEdgeMaskFromWavefront(fileEdgeMask, fileEdgeMaskMm);
        }
    }

    if (md->isEllipse() && md->m_verticalAxis > md->diameter){
        spdlog::get("logger")->info("Wavefront load ellipse axis clamp: vertical axis {} exceeded horizontal axis {}. Vertical axis was clamped to {}.",
                                     md->m_verticalAxis, md->diameter, md->diameter);
        md->setMinorAxis(md->diameter);
    }

    wf->diameter = diam;
    wf->roc = roc;
    wf->lambda = lambda;
    wf->zernEnablesApplied = zernEnables;
    wf->gbEnabled = m_GB_enabled;
    wf->gbValue = m_gbValue;
    wf->wasSmoothed = false;

    return wf;
}
void SurfaceManager::downSizeWf(wavefront *wf){
    int newcols, newrows;
    qDebug() << "downSize1" << wf->data.rows << wf->data.cols << wf->m_outside.m_center;
    newcols = newrows = Settings2::getInstance()->m_general->wavefrontSize();
    if (newcols < wf->data.cols){
        double xscale;
        xscale = (double)newcols/wf->data.cols;
        cv::Mat resized = wf->data.clone();
        cv::resize(wf->data, wf->data, cv::Size(newrows, newcols));

        // change outside and inside boundaries
        wf->m_outside.scale(xscale);
        wf->m_inside.scale(xscale);

    }
    qDebug() << "downSize2" << wf->data.rows << wf->data.cols << wf->m_outside.m_center;
}

bool SurfaceManager::loadWavefront(const QString &fileName){

    emit enableControls(false);
    bool mirrorParamsChanged = false;

    std::ifstream file(fileName.toStdString().c_str());
    if (!file) {
        QString b = "Can not read file " + fileName + " " +strerror(errno);
        QMessageBox::warning(NULL, tr("Read Wavefront File"),b);
    }
    wavefront *wf;
    spdlog::get("logger")->trace("loadWavefront()");
    removeDemoWaveFronts();

        wf = readWaveFront(fileName);
        m_wavefronts << wf;

        wf->name = fileName;

        m_surfaceTools->addWaveFront(wf->name);
        m_currentNdx = m_wavefronts.size()-1;
        m_surfaceTools->select(m_currentNdx);

    // if resize to smaller
    if (Settings2::getInstance()->m_general->shouldDownsize()){
        spdlog::get("logger")->trace("loadWavefront() downSize");
        downSizeWf(wf);
    }
    makeMask(m_currentNdx);
    m_surface_finished = false;
    try {
        generateSurfacefromWavefront(m_currentNdx);
    }
    catch (int i){
        deleteCurrent();
        spdlog::get("logger")->critical("loadWavefront() crash while generating surface");
        throw i;
    }

    return mirrorParamsChanged;
}
void SurfaceManager::deleteCurrent(){
    if (m_wavefronts.size() == 0)
        return;
    if (m_wavefronts.length()) {
        emit deleteWavefront(m_currentNdx);
        delete m_wavefronts[m_currentNdx];
        m_wavefronts.removeAt(m_currentNdx);

        if (m_currentNdx > 0)
            --m_currentNdx;
    }

    if (m_wavefronts.length() > 0) {

        sendSurface(m_wavefronts[m_currentNdx]);
    }
    else
        useDemoWaveFront();

    emit currentNdxChanged(m_currentNdx);
}
/*
void SurfaceManager::processSmoothing(){
    if (m_wavefronts.size() == 0)
        return;

    wavefront *wf = m_wavefronts[m_currentNdx];
    if (m_GB_enabled){
        if (wf->wasSmoothed != m_GB_enabled || wf->GBSmoothingValue != m_gbValue) {
            // compute blur radius
            int gaussianRad = 2. * wf->m_outside.m_radius * m_gbValue * .01;
            gaussianRad &= 0xfffffffe;
            ++gaussianRad;
            cv::GaussianBlur( wf->nulledData.clone(), wf->workData,
                              cv::Size( gaussianRad, gaussianRad ),0,0,cv::BORDER_REFLECT);
        }
    }
    else if (wf->wasSmoothed == true) {
        wf->workData = wf->nulledData.clone();
    }

    sendSurface(wf);
}*/

void SurfaceManager::next(){
    if (m_wavefronts.size() == 0)
        return;
    if (m_currentNdx < m_wavefronts.length()-1)
        ++m_currentNdx;
    else
        m_currentNdx = 0;
    sendSurface(m_wavefronts[m_currentNdx]);


}

void SurfaceManager::previous(){
    if (m_wavefronts.size() == 0)
        return;
    if (m_currentNdx > 0) {
        --m_currentNdx;
    }
    else
        m_currentNdx = m_wavefronts.length()-1;

    sendSurface(m_wavefronts[m_currentNdx]);
}
QVector<int> histo(const std::vector<double> &data, int bins, double min, double max){
    QVector<int> h(bins, 0);
    double interval = (max - min)/bins;
    for (unsigned int i = 0; i < data.size(); ++i){
        double to = interval;
        for (int j = 0; j <  bins; ++j){
            if (data[i] < to) {
                ++h[j];
                break;
            }
            to += interval;
        }
    }
    return h;
}
#include "statsview.h"
void SurfaceManager::saveAllWaveFrontStats(){

    if (m_wavefronts.size() == 0)
        return;
    statsView * sv = new statsView(this);
    sv->setAttribute(Qt::WA_DeleteOnClose);
    sv->show();
    return;
}
void SurfaceManager::enableTools(){

    m_toolsEnableTimer->stop();

    m_surfaceTools->setEnabled(true);


}

void SurfaceManager::surfaceGenFinished() {
    if (workToDo > 0)
        emit progress(++workProgress);

    m_surface_finished = true;
    loadComplete();

    if (workProgress == workToDo)
        workToDo = 0;

}

void SurfaceManager::loadComplete(){

    m_toolsEnableTimer->start(1000);
    if (m_wavefronts.size() > 0){
        sendSurface(m_wavefronts[m_currentNdx]);
        computeMetrics(m_wavefronts[m_currentNdx]);
    }
}
int cnt = 0;
// Update all surfaces since some control has changed.  Skip current surface it has already been done
void SurfaceManager::backGroundUpdate(){

    zernikeProcess &zp = *zernikeProcess::get_Instance();
    m_waveFrontTimer->stop();
    workProgress = 0;
    m_surfaceTools->setEnabled(false);
    QList<int> doThese =  m_surfaceTools->SelectedWaveFronts();
    workToDo = doThese.size();
    pd->setLabelText("Updating Selected Surfaces");
    pd->setRange(0,doThese.size());
    foreach (int i, doThese){
        qDebug() << "updating these" << doThese << i << ++cnt;
        m_wavefronts[i]->dirtyZerns = true;
        m_wavefronts[i]->wasSmoothed = false;
        makeMask(i);
        try {
            zp.m_bDontProcessEvents=true;
            generateSurfacefromWavefront(i);
            zp.m_bDontProcessEvents=false;
        }
        catch (int i) {
            qWarning() << "Exception caught in generateSurfacefromWavefront:" << i;
            break;
        }
    }
qDebug() << "done with these";
    m_ignoreInverse = false;
}



void SurfaceManager::averageWavefrontIndices(QList<int> list){
    if (list.length() < 2){
            QMessageBox::warning(0,"Warning", "Select at least two wave fronts to be averaged.");
            return;
    }
    qDebug() << "average these"<< list;
    QList<wavefront *> wflist;
    for (int i = 0; i < list.size(); ++i){
        wflist.append(m_wavefronts[list[i]]);
    }
    average(wflist);
}


// Accuracy of averaging the selected wave fronts (interferograms of one
// direction).  Shown in a window and written to Accuracy.pdf in the folder of
// the interferograms, replacing the previous one.
void SurfaceManager::igramAccuracy(QList<int> list){
    if (list.size() < 4){
        QMessageBox::warning(0, "Accuracy", "Select at least four wave fronts.");
        return;
    }
    std::sort(list.begin(), list.end());   // the order they were made in
    QList<wavefront *> wfs;
    for (int i : list)
        wfs << m_wavefronts[i];
    QApplication::setOverrideCursor(Qt::WaitCursor);
    AccuracyResult r = computeIgramAccuracy(wfs);
    QApplication::restoreOverrideCursor();
    if (!r.valid){
        QMessageBox::warning(0, "Accuracy", r.error);
        return;
    }
    QString folder = wfs[0]->sourceFolder;
    if (folder.isEmpty())
        folder = QSettings().value("lastPath", "").toString();
    QString pdf = folder.isEmpty() ? QString() : QDir(folder).filePath("Accuracy.pdf");
    QString title = QString("%1 wave fronts, %2 ... %3")
                    .arg(wfs.size())
                    .arg(QFileInfo(wfs.first()->name).fileName())
                    .arg(QFileInfo(wfs.last()->name).fileName());
    if (!folder.isEmpty())
        title += " - " + QDir::toNativeSeparators(folder);
    // Marked before the window is shown, so it works whether it stays open or is closed.
    // Yellow dot = deviating, red dot = far out (and selected: just press Delete).
    QList<int> flags;
    for (int i = 0; i < m_wavefronts.size(); ++i)
        flags << 0;
    for (size_t k = 0; k < r.shots.size() && (int)k < list.size(); ++k)
        if (list[k] >= 0 && list[k] < flags.size())
            flags[list[k]] = r.shots[k].flag;
    m_surfaceTools->markWaveFronts(flags);
    showAccuracyReport(r, title, pdf, (QWidget *)parent());
}

// Accuracy without any window or PDF (used by Abracadabra): one flag per wave front of
// `wfs` (0 ok, 1 deviating, 2 far out), in the same order.  Empty list = it failed, why is in *error.
QList<int> SurfaceManager::accuracyFlags(const QList<wavefront *> &wfs, QString *error){
    QList<int> flags;
    QApplication::setOverrideCursor(Qt::WaitCursor);
    AccuracyResult r = computeIgramAccuracy(wfs);
    QApplication::restoreOverrideCursor();
    if (!r.valid){
        if (error)
            *error = r.error;
        return flags;
    }
    for (int k = 0; k < wfs.size(); ++k)
        flags << ((size_t)k < r.shots.size() ? r.shots[k].flag : 0);
    return flags;
}

// Accuracy of `wfs` written to Accuracy.pdf in `folder`, no window (Abracadabra).
// Returns the PDF path, "" if it could not be written.
QString SurfaceManager::writeAccuracyPdf(const QList<wavefront *> &wfs, const QString &folder){
    if (wfs.size() < 4 || folder.isEmpty())
        return QString();
    QApplication::setOverrideCursor(Qt::WaitCursor);
    AccuracyResult r = computeIgramAccuracy(wfs);
    QApplication::restoreOverrideCursor();
    if (!r.valid)
        return QString();
    QString title = QString("%1 wave fronts, %2 ... %3 - %4")
                    .arg(wfs.size())
                    .arg(QFileInfo(wfs.first()->name).fileName())
                    .arg(QFileInfo(wfs.last()->name).fileName())
                    .arg(QDir::toNativeSeparators(folder));
    return showAccuracyReport(r, title, QDir(folder).filePath("Accuracy.pdf"), nullptr, false);
}

// Accuracy again and again: far out (red) wave fronts are deleted until none is left.  `wfs`
// are in the order they were made in; the deleted ones are removed from it.  The yellow/red
// dots are left on the list.  false = stopped before the end, the reason is in `error`.
bool SurfaceManager::cleanByAccuracy(QList<wavefront *> &wfs, int &removed, QString &error){
    removed = 0;
    for (int pass = 0; pass < 100; ++pass){
        if (EscapeCancel::requested()){
            error = tr("Stopped (Escape).");
            return false;
        }
        if (wfs.size() < 4){
            error = tr("Only %1 wave fronts left, Accuracy needs at least four.").arg(wfs.size());
            return false;
        }
        QString err;
        QList<int> f = accuracyFlags(wfs, &err);
        if (f.isEmpty()){
            error = err;
            return false;
        }
        QList<int> all;
        for (int i = 0; i < m_wavefronts.size(); ++i)
            all << 0;
        QList<int> red;                       // indexes in m_wavefronts
        for (int k = 0; k < wfs.size(); ++k){
            int ndx = m_wavefronts.indexOf(wfs[k]);
            if (ndx < 0)
                continue;
            all[ndx] = f[k];
            if (f[k] == 2)
                red << ndx;
        }
        m_surfaceTools->markWaveFronts(all);
        if (red.isEmpty())
            return true;
        std::sort(red.begin(), red.end(), std::greater<int>());
        for (int ndx : red)
            wfs.removeAll(m_wavefronts[ndx]);   // before they are deleted
        deleteWaveFronts(red);
        removed += red.size();
    }
    error = tr("Still red points after 100 rounds of Accuracy.");
    return false;
}

// The interferogram the current wave front was just made from.
void SurfaceManager::setCurrentSourceFolder(const QString &folder){
    if (m_currentNdx >= 0 && m_currentNdx < m_wavefronts.size())
        m_wavefronts[m_currentNdx]->sourceFolder = folder;
}

#include "ccswappeddlg.h"
// Inputs to an average do not all cover the same pixels: two outlines of the
// same mirror often differ by half a pixel in center (320,320 vs 320,319.5 on
// a 640 grid), and a counter rotated wavefront is exactly 0 outside its own
// outline.  The average keeps the outline of its first input and makeMask()
// rebuilds the mask from it (also when the .wft is read back), so a thin ring
// of edge pixels got only some of the inputs and was still divided by N - a
// row of spikes of a fraction of the tilt, i.e. up to waves, around the edge
// (AR2634 session 186, 8 rotations: 299 pixels with 3 of 8 inputs).
// Extend each input a few pixels past its own edge before summing: only
// pixels that are exactly 0 (no data) are filled, from the mean of their valid
// 8 neighbours, so the obstruction and ignored regions, which carry data, are
// not touched.
static cv::Mat extendIntoEmptyEdge(const cv::Mat &src, int pixels)
{
    cv::Mat d = src.clone();
    for (int it = 0; it < pixels; ++it){
        cv::Mat next = d.clone();
        bool changed = false;
        for (int y = 0; y < d.rows; ++y){
            for (int x = 0; x < d.cols; ++x){
                if (d.at<double>(y,x) != 0.)
                    continue;
                double sum = 0.;
                int cnt = 0;
                for (int dy = -1; dy <= 1; ++dy){
                    int yy = y + dy;
                    if (yy < 0 || yy >= d.rows) continue;
                    for (int dx = -1; dx <= 1; ++dx){
                        int xx = x + dx;
                        if ((dx == 0 && dy == 0) || xx < 0 || xx >= d.cols) continue;
                        double v = d.at<double>(yy,xx);
                        if (v != 0.){
                            sum += v;
                            ++cnt;
                        }
                    }
                }
                if (cnt > 0){
                    next.at<double>(y,x) = sum / cnt;
                    changed = true;
                }
            }
        }
        d = next;
        if (!changed)
            break;
    }
    return d;
}

// defined with computeStandAstig(); average() fills the rim of the average with it
static cv::Mat standMapFromZernikes(const wavefront &wf, const std::vector<double> &zerns,
                                    const QVector<int> &terms);

// The mask of an average keeps only the pixels every input had, but it is not saved in
// the .wft and generateSurfacefromWavefront() draws the full circle again right after the
// Zernike fit, so the band between them would still carry whatever the average had there
// (extendIntoEmptyEdge() copies, or sums of only some of the inputs): in the map, in the
// RMS, in the .wft and in every program that reads it (AR Figuring) - only the .zrn was
// without them.  Zeros would not do there (subtract(), rotate() and cv::resize() take
// them as data).  On entry wf->mask is the reduced mask: fit the Zernikes on it and put
// the fitted surface into the band.  Points on the fit do not move a least squares fit,
// so the refit over the full circle that follows gives the same terms.  AR2634 session
// 186 (8 directions): zones 96.4 -> 97.0 at the edge, RMS 0.0272 -> 0.0262, the same as
// the reduced mask alone, and the .wft read back gives them too.
void SurfaceManager::fillRimFromFit(wavefront *wf){
    const cv::Mat keep = wf->mask.clone();
    wf->workMask = keep.clone();
    wf->dirtyZerns = true;
    generateSurfacefromWavefront(wf);                 // the fit on the reduced mask
    if (!mirrorDlg::get_Instance()->isEllipse() && wf->mask.size() == keep.size()){
        cv::Mat band = wf->mask.clone();              // full circle again (makeMask)
        band.setTo(0, keep);
        // Only the outer edge.  Next to the hole the band comes from the holes of the
        // inputs (their centres differ by up to half a pixel), and there the fit is no
        // good: annular Zernikes start at annularObsPercentClear() (151 px on AR2634),
        // the hole is at 137, so at 138 px the fit stood +0.11 (up to +0.29) above the
        // inputs.  Those pixels keep the average of the inputs (2.17, 8.12.2026).
        {
            const double cx = wf->m_outside.m_center.x(), cy = wf->m_outside.m_center.y();
            const double rIn2 = std::pow(0.75 * wf->m_outside.m_radius, 2);
            for (int y = 0; y < band.rows; ++y)
                for (int x = 0; x < band.cols; ++x)
                    if ((x - cx) * (x - cx) + (y - cy) * (y - cy) < rIn2)
                        band.at<uchar>(y, x) = 0;
        }
        if (cv::countNonZero(band) > 0){
            QVector<int> terms;      // the terms the surface is nulled with (Z_TERMS)
            for (int z = 0; z < (int)wf->InputZerns.size() && z < Z_TERMS; ++z)
                terms << z;
            const cv::Mat fitted = standMapFromZernikes(*wf, wf->InputZerns, terms);
            if (!terms.isEmpty() && cv::countNonZero(cv::Mat(fitted != 0.)) > 0)
                fitted.copyTo(wf->data, band);
        }
    }
    wf->dirtyZerns = true;      // the first call released nulledData: fit and null again
}

void SurfaceManager::average(QList<wavefront *> wfList){
    // The mask makes this feature not so straight forward.  The center obstruction might be masked.  There
    // may be one or more regions that are masked and shouldn't be averaged in.
    // However we can't just skip a region completely because it will always have very large offset and tilt.
    // Visually what you see as a wavefront is hiding a huge amount of tilt (and defocus and more).  Unless every
    // wavefront has the same amount of tilt, then skipping over one wavefront will add many waves of error in the
    // resulting average.  This would show up as a huge bump/hole in the mirror.
    //
    // The solution that Dale came up with works great. He uses all the zernike terms to come up with a smoothed
    // area of the wavefront.  A prediction of what that area should look like based on all the zernike terms.
    // If you process an igram with an "ignore region" and set gaussian blur to zero then you can clearly see
    // the region in 3d view and understand better what I am referring to.


    // check that all the cc have the same sign
    bool sign = wfList[0]->InputZerns[8] < 0;
    bool someReversed = false;
    bool needsUpdate = false;
    foreach (wavefront *wf, wfList){
        if ((wf->InputZerns[8] < 0) !=  sign)
        {
            someReversed = true;
            break;
        }
    }
    if (someReversed){
        CCSwappedDlg dlg;
        if (dlg.exec()){
            foreach(wavefront *wf, wfList){
                if ((wf->InputZerns[8] < 0 && dlg.getSelection() == NEGATIVE) ||
                    (wf->InputZerns[8] > 0 && dlg.getSelection() == POSITIVE))
                {
                    wf->data *= -1;
                    wf->dirtyZerns = true;
                    wf->wasSmoothed = false;
                    m_surface_finished = false;
                    needsUpdate = true;
                    generateSurfacefromWavefront(wf);
                }
            }
        }
        else {
            QApplication::restoreOverrideCursor();
            return;
        }
    }

    // normalize the size to the most common size

    QHash<QString,QList<int>> sizes;
    for (int i = 0; i < wfList.size(); ++i){
        QString size =  QString("%1 %2").arg(wfList[i]->data.rows).arg(wfList[i]->data.cols);
        if (sizes.find(size)!= sizes.end())
        {
            sizes[size].append( i);
        }
        else {
            QList<int> l;
            l << i;
            sizes[size] = l;
        }
    }
    int max = 0;
    QString maxkey;
    qDebug() << "sizes" << sizes;

    foreach(QString v, sizes.keys()){
        int a = sizes[v].length();
        if (a > max) {
            max = a;
            maxkey = v;
            qDebug() << "max" << v << max;
        }
    }
    int rrows, rcols;

    QTextStream s(&maxkey);

    s >> rrows >> rcols;


    QApplication::setOverrideCursor(Qt::WaitCursor);

    cv::Mat mask = wfList[sizes[maxkey][0]]->workMask.clone();
    if (mask.cols != rcols || mask.rows != rrows){
        cv::resize(mask,mask,cv::Size(rrows,rcols));
    }

    cv::Mat sum = cv::Mat::zeros(rrows,rcols, m_wavefronts[m_currentNdx]->data.type());
    cv::Mat resizedImage;

    for (int j = 0; j < wfList.size(); ++j){

        cv::Mat resizedMask = wfList[j]->workMask.clone();
        resizedImage = wfList[j]->data;
        if (resizedMask.cols != rcols || resizedMask.rows != rrows){
            cv::resize(wfList[j]->workMask,resizedMask, cv::Size(rrows,rcols));
            cv::resize(wfList[j]->data, resizedImage, cv::Size(rrows,rcols));
        }
        cv::bitwise_and(mask, resizedMask, mask);
        // Keep only the pixels where this input has real data.  The work mask is a circle
        // R-2 around the input's own centre, but a rotated input loses its outermost pixels
        // and the centres differ by half a pixel (320 / 319.5), so the circle reaches 1-3 px
        // past the data.  There extendIntoEmptyEdge() only copies the neighbours: on a
        // surface that still carries its power the edge falls ~0.24 wave per pixel, so the
        // copies stand up to 0.25 / 0.5 / 1.0 wave above it 1 / 2 / 3 px out - the sharp
        // spikes around the rim of the average of 4 or 8 directions (AR2634, 8.12.2026).
        cv::Mat hasData = (resizedImage != 0.);
        cv::bitwise_and(mask, hasData, mask);

        sum  += extendIntoEmptyEdge(resizedImage, 3);
    }

    cv::Mat masked;
    sum = sum/wfList.size();


    wavefront *wf = new wavefront();
    *wf = *wfList[sizes[maxkey][0]];// copy in all the parameters (e.g. m_inside, lambda, diameter) from first wavefront to average
    wf->rotationNoise = RotationNoise();   // belonged to the first input, not to the average
    wf->standInfo.clear();
    wf->data = sum.clone();
    wf->mask = mask;
    wf->workMask = mask.clone();
    wf->m_origin = WavefrontOrigin::Average;
    m_wavefronts << wf;
    wf->wasSmoothed = false;
    wf->name = "Average.wft";
    wf->dirtyZerns = true;
    m_surfaceTools->addWaveFront(wf->name);
    m_currentNdx = m_wavefronts.size()-1;
    wf->regions.clear();
    makeMask(wf);
    // makeMask() draws a fresh circle from m_outside.  Keep only the pixels every input
    // had: on AR2634 (8 directions) the circle of the average sat 0.5 px off the data
    // and took in a band 1.5 px wide that extendIntoEmptyEdge() had only filled in -
    // 2-3 times the noise of the rest of the edge.
    if (mask.size() == wf->mask.size()){
        cv::bitwise_and(wf->mask, mask, wf->mask);
        wf->workMask = wf->mask.clone();
        fillRimFromFit(wf);
    }
    generateSurfacefromWavefront(m_currentNdx);

    m_surfaceTools->select(m_currentNdx);
    if (needsUpdate)
        m_waveFrontTimer->start(1000);
    else
       loadComplete();
    QApplication::restoreOverrideCursor();
}
#include "averagewavefrontfilesdlg.h"
void SurfaceManager::averageComplete(wavefront *wf){
    wf->rotationNoise = RotationNoise();   // read from the first file, not true of the average
    wf->standInfo.clear();
    // the dialog's mask: the outer circles of the inputs where every input has data
    const cv::Mat have = wf->mask.clone();
    m_wavefronts << wf;
    wf->wasSmoothed = false;
    wf->name = "Average.wft";
    wf->dirtyZerns = true;
    wf->m_origin = WavefrontOrigin::Average;
    m_surfaceTools->addWaveFront(wf->name);
    m_currentNdx = m_wavefronts.size()-1;
    makeMask(wf);                         // full circle with the hole, as average() does
    if (have.size() == wf->mask.size()){
        cv::bitwise_and(wf->mask, have, wf->mask);
        fillRimFromFit(wf);
    }
    wf->workMask = wf->mask.clone();
    m_surface_finished = false;
    generateSurfacefromWavefront(m_currentNdx);
    m_surfaceTools->select(m_currentNdx);
}

void SurfaceManager::averageWavefrontFiles(const QStringList &files){
    averageWaveFrontFilesDlg dlg(files, this);
    connect(&dlg, &averageWaveFrontFilesDlg::averageComplete, this, &SurfaceManager::averageComplete);
    if (dlg.exec()){

    }

}

// strict: make a pixel only where all 4 neighbours of its source point are inside the
// mask, else leave it 0.  bilinear() falls back to one neighbour (or to pixels 2 away)
// at the edge; the surface there still carries its power and falls ~0.24 wave per pixel,
// so those values stood up to +0.29 above it in the last pixel of a rotated input, and
// +0.16 in the average of 8 directions (AR2634 session 186 with 2.16, 8.12.2026).
cv::Mat rotate(wavefront * wf, cv::Mat_<uint8_t> outerMask, double ang, bool strict = false){
    // returns a rotated matrix ready to be dumped directly into the new_wf->data
    // does not rotate regions, or inner obstruction circle
    // This uses the mask in wf->mask to decide if data can be used or not
    //
    // outerMask masks only the outer border - beyond the mirror's edge
    double rad = ang * M_PI/180.;

    double sina = sin(rad);
    if (fabs(sina) < .00001) sina = 0.;

    double cosa = cos(rad);
    if (fabs(cosa) < .00001)
        cosa = 0.;
    double xcen = wf->m_outside.m_center.x();
    double ycen = wf->m_outside.m_center.y();

    cv::Mat rotated = cv::Mat::zeros(wf->data.size(), wf->data.type());

    for (int y = 0; y < wf->data.rows; ++y)
    {

        for (int x = 0; x < wf->data.cols; ++x)
        {
            double sx = (double)x  - xcen;
            double sy = (double)y  - ycen;
            double x1 = sx * cosa - sy * sina + xcen;
            double y1 = sx * sina + sy * cosa + ycen;
            if (outerMask.at<uchar>(y,x) != 0)
            {
                if (strict){
                    const int fx = (int)floor(x1), fy = (int)floor(y1);
                    if (fx < 0 || fy < 0 || fx + 1 >= outerMask.cols || fy + 1 >= outerMask.rows ||
                        !outerMask(fy, fx) || !outerMask(fy, fx + 1) ||
                        !outerMask(fy + 1, fx) || !outerMask(fy + 1, fx + 1))
                        continue;
                }
                double v = bilinear(wf->data,outerMask, x1,y1);
                if (v == 0.){
                    qDebug() <<"(v == 0)" << x1 << y1 << x << y << wf->data.at<double>(y1,x1);
                }
                rotated.at<double>(y,x) = v;
            }
        }
    }
    return rotated;
}

void SurfaceManager::rotateThese(double angle, QList<int> list){
    workToDo = list.size();
    workProgress = 0;
    pd->setLabelText("Rotating Wavefronts");
    pd->setRange(0, list.size());
    for (int i = 0; i < list.size(); ++i) {
        wavefront *oldWf = m_wavefronts[list[i]];
        QStringList l = oldWf->name.split('.');
        QString newName = QString("%1_%2%3.wft").arg(l[0]).arg((angle >= 0) ? "CW":"CCW").arg(fabs(angle), 5, 'f', 1, QLatin1Char('0')); // clazy:exclude=qstring-arg
        wavefront *wf = new wavefront();
        *wf = *oldWf; // copy everything to new wavefront including basic things like diameter,wavelength,origin
        wf->standInfo.clear();   // its mirror terms are in the frame before rotating
        //emit nameChanged(wf->name, newName);

        wf->name = newName;
        cv::Mat tmp;
        m_wavefronts << wf;
        m_surfaceTools->addWaveFront(wf->name);
        m_currentNdx = m_wavefronts.size()-1;
        m_surfaceTools->select(m_currentNdx);
        //wf->mask = cv::Mat::zeros(wf->data.size(), CV_8UC1);
        //uchar ones = 0xff;
        //fillCircle(wf->mask, wf->m_outside.m_center.x(), wf->m_outside.m_center.y(),
                   //wf->m_outside.m_radius, &ones);

        double rad = -angle * M_PI/180.;
//        cv::Mat t = cv::Mat::zeros(wf->data.size(), CV_8UC1);
//        double xsum = 0;
//        double ysum = 0;
//        int cnt = 0;
//        for (int y = 0; y < t.rows; ++y){
//            for (int x = 0; x < t.cols; ++x){
//                if (wf->data.at<double>(y,x) == 0.){
//                    t.at<uchar>(y,x) = 255;
//                    xsum += x;
//                    ysum += y;
//                    ++cnt;
//                }
//            }
//        }
//        qDebug() << "center issue"<< xsum/cnt << ysum/cnt;
//        cv::imshow("ttt", t);
//        cv::waitKey(1);

        double sina = sin(rad);
        double cosa = cos(rad);

        double sx = wf->m_inside.m_center.x() - wf->m_outside.m_center.x();
        double sy = wf->m_inside.m_center.y() - wf->m_outside.m_center.y();

        wf->m_inside.m_center.rx() = sx * cosa - sy * sina + wf->m_outside.m_center.x();
        wf->m_inside.m_center.ry() = sx * sina + sy * cosa + wf->m_outside.m_center.y();

        makeMask(m_currentNdx, false); // do outer mask only at first as it is needed for rotate function
        cv::Mat rotated = rotate(wf, wf->mask, angle, true);

        wf->data = rotated.clone();
        makeMask(m_currentNdx); // now do full mask that includes inner obstruction circle
        wf->dirtyZerns = true;
        wf->wasSmoothed = false;
        m_surface_finished = false;
        // The strict rotation leaves 0 where it could not interpolate (about the last pixel
        // of the edge): fit on the pixels it made and fill those from the fit, as average()
        // does with its rim.
        if (wf->mask.size() == rotated.size()){
            cv::Mat made = (wf->data != 0.);
            cv::bitwise_and(wf->mask, made, wf->mask);
            fillRimFromFit(wf);
        }
        generateSurfacefromWavefront(m_currentNdx);
    }
    loadComplete();
}

void SurfaceManager::subtract(wavefront *wf1, wavefront *wf2, bool use_null){

    int size1 = wf1->data.rows * wf1->data.cols;
    int size2 = wf2->data.rows * wf2->data.cols;
    cv::Mat resize = wf2->data.clone();
    cv::Mat mask = wf2->mask.clone();
    if (size1 != size2) {
        cv::resize(resize,resize, cv::Size(wf1->data.cols, wf1->data.rows));
        cv::resize(mask, mask, cv::Size(wf1->data.cols, wf1->data.rows));
    }

    cv::bitwise_and(mask, wf1->mask, mask);
    cv::Mat masked;
    cv::Mat result = wf1->data - resize;

    //result.copyTo(masked, mask);
    wavefront *resultwf = new wavefront;
    *resultwf = *wf1;
    resultwf->rotationNoise = RotationNoise();   // the difference has a noise of its own
    resultwf->standInfo.clear();
    resultwf->data = result.clone();
    resultwf->mask = mask.clone();
    resultwf->workMask = mask.clone();
    resultwf->m_origin = WavefrontOrigin::Subtraction;
    m_wavefronts << resultwf;
    m_currentNdx = m_wavefronts.size() -1;

    QStringList n1 = wf1->name.split("/");
    QStringList n2 = wf2->name.split("/");
    resultwf->name = n1[n1.size()-1] + "-" + n2[n2.size()-1];
    m_surfaceTools->addWaveFront(resultwf->name);
    resultwf->dirtyZerns = true;
    resultwf->wasSmoothed = false;

    m_surface_finished = false;
    if (!use_null){
        resultwf->useSANull = false;
    }
    generateSurfacefromWavefront(m_currentNdx);

    m_surfaceTools->select(m_currentNdx);
    loadComplete();
}

void SurfaceManager::subtractWavefronts(){
    QList<QString> list;
    QList<int> doThese =  m_surfaceTools->SelectedWaveFronts();
    QList<int> indexes;
    for (int i = 0; i < m_wavefronts.size(); ++i){
        if (!doThese.contains(i)) {
             list.append(m_wavefronts[i]->name);
             indexes.append(i);
        }
    }
    subtractWavefronatsDlg dlg(list);
    QScreen *screen = QGuiApplication::primaryScreen();
    QSizeF physicalSize = screen->availableSize();
    dlg.resize(physicalSize.width()/2,physicalSize.height()/2);
    if (dlg.exec()){
        int ndx2 = dlg.getSelected();
        if (ndx2 == -1){
            QMessageBox::warning(0,"Warning", "No wavefront was selected.");
            return;
        }
        wavefront *wf1 = m_wavefronts[m_currentNdx];
        wavefront *wf2 = m_wavefronts[indexes[ndx2]];
        subtract(wf1,wf2, dlg.use_null);
    }
}

void SurfaceManager::transfrom(const QList<int> &list){
    RotationDlg dlg(list);
    connect(&dlg, &RotationDlg::rotateTheseSig, this, &SurfaceManager::rotateThese);
    dlg.exec();

}
void SurfaceManager::invert(QList<int> list){
    workToDo = list.size();
    workProgress = 0;
    pd->setLabelText("Inverting Wavefronts");
    pd->setRange(0, list.size());
    for (int i = 0; i < list.size(); ++i) {
        m_wavefronts[list[i]]->data *= -1;
        m_wavefronts[list[i]]->dirtyZerns = true;
        m_wavefronts[list[i]]->wasSmoothed = false;
        m_wavefronts[list[i]]->m_manuallyInverted = true;
    }
    m_waveFrontTimer->start(500);
}

void SurfaceManager::filter(){
    wavefrontFilterDlg dlg;
    dlg.setRemoveFileMode();
    connect(&dlg, &wavefrontFilterDlg::waveWasSelected,this, &SurfaceManager::wavefrontDClicked);

    for (int ndx= 0; ndx < m_wavefronts.size(); ++ndx) {
        wavefront *wf = m_wavefronts[ndx];
        QStringList paths = wf->name.split("/");
        QStringList tmp;
        if (paths.size() > 1)
            tmp = paths.mid(paths.size()-2,-1);
        else
            tmp = paths;

        dlg.addRMSValue(tmp.join("/"), QPointF(ndx,wf->std));
        dlg.addAstigValue(tmp.join("/"), QPointF(wf->InputZerns[4], wf->InputZerns[5]));
    }

    dlg.plot();
    if (dlg.exec()){
        for (int i = m_wavefronts.size()-1; i >= 0; --i){
            wavefront *wf = m_wavefronts[i];
            if (wf->std > dlg.rms()){
                if (dlg.shouldFilterFile()){
                    QFile file (wf->name);
                    file.remove();
                }
                if (dlg.shouldFilterWavefront()){
                    m_currentNdx = i;
                    deleteCurrent();
                }
            }
        }

    }
}

#include "wftexaminer.h"
double wrapAngle(double angle){
    if (angle < -360){
        angle += 360;
    }
    if (angle >= 360)
        angle -= 360;
    return angle;
}
void SurfaceManager::inspectWavefront(){
    wftExaminer *wex = new wftExaminer(m_wavefronts[m_currentNdx], nullptr);
    wex->setAttribute(Qt::WA_DeleteOnClose);
    if (parent()) {
        QObject::connect(parent(), &QObject::destroyed, wex, &QWidget::close);
    }
    QObject::connect(qApp, &QCoreApplication::aboutToQuit, wex, &QWidget::close);
    wex->show();
}


#include <sstream>

#include <QMap>

void plotlineThruAstigs(QwtPlot *plt, cv::Mat xastig, cv::Mat yastig, const QList<rotationDef *>&list){

  QList<rotationDef *> tmplist = list;
  QList<QPointF> values;
  for (int i = 0; i < list.size(); ++i){
      values << QPointF(xastig.at<double>(i,0), yastig.at<double>(i,0));
  }
    while (tmplist.size()){

        double angle = tmplist.front()->angle;
        double x1 = values.front().x();
        double y1 = values.front().y();
        for (int j = 1; j < tmplist.size(); ++j){
            if (fabs(angle - tmplist[j]->angle) == 90 || fabs(tmplist[j]->angle - angle) == 90){
                double x2 = values[j].x();
                double y2 = values[j].y();
                QwtPlotCurve *curve = new QwtPlotCurve();
                curve->setItemAttribute(QwtPlotItem::Legend, false);
                QPolygonF line;

                line << QPointF(x1,y1);
                line << QPointF(x2,y2);
                curve->setSamples(line);
                curve->attach(plt);
                tmplist.removeAt(j);
                values.removeAt(j);
                break;
            }
        }
        tmplist.removeFirst();
        values.removeFirst();
    }

}

// The DPI QTextDocument assumes for an image's pixels when it prints: it lays an
// image out at pixels * printerDpi / qt_defaultDpi(), and qt_defaultDpi() is the
// primary screen's logical DPI (96 at 100% Windows scaling, 120 at 125%, 144 at
// 150%).  Images sized in these pixels come out the same physical size in the PDF
// whatever screen made them.  The monitor's physical DPI, or a fixed 96, made the
// report images grow or shrink with the screen, up to running off the page.
qreal reportImageDpi(){
    if (QCoreApplication::testAttribute(Qt::AA_Use96Dpi))
        return 96.;
    QScreen *screen = QGuiApplication::primaryScreen();
    return screen ? qRound(screen->logicalDotsPerInchY()) : 96.;
}

// Scale a report image to the given width, or down to maxHeight when that would
// make it taller: QTextDocument cannot keep an image taller than the page on one
// page and prints it cut in two across a page break.
static QImage fitReportImage(const QImage &img, double width, int maxHeight){
    QImage out = img.scaledToWidth(qRound(width), Qt::SmoothTransformation);
    if (out.height() > maxHeight)
        out = img.scaledToHeight(maxHeight, Qt::SmoothTransformation);
    return out;
}

int getImageSize(QPrinter &printer){
    qreal screenDPI = reportImageDpi();

    int Width;

    printer.setPageSize(QPageSize(printer.pageLayout().pageSize()));
    QPainter painterPDF( &printer );

    // I want to create images that are about 1/2 as wide as the printer paper.
    // So get the printer paper size
    // THen get the screen resolution
    // then calculate how many pixels create that size image on the screen

    // get the size of the printed page in inches.
    QSize printerSizePixels = printer.pageLayout().paintRectPixels(printer.resolution()).size();
    qreal pageWidthInches = printerSizePixels.width()/printer.resolution();
    qreal imageWidthInches= .8 * pageWidthInches/2;

    Width = imageWidthInches * screenDPI;
    return Width;
}
// calculate stand astig for each input
// for each input rotate the average by the input angle and subtract it from the input
// plot the astig of each of the inputs which will be the stand only astig.
// on input list is the list of wavefront files and thier rotation angle.
//     inputs are the actual wavefronts at original rotations.
//     avgNdx is the index in the m_wavefronts list of the average with stand removed.
// Fit the data to the rectangle the picture is about to be drawn in, then draw
// it.  This used to go through the widget's canvas, which is not what
// QwtPlotRenderer lays the picture out in - and on a plot that has never been
// shown the canvas may never have been laid out at all.  That was the whole
// story of the first plot of every group coming out oval and at a different
// scale while all the later ones were right.
static void renderPlot(QwtPlotRenderer &renderer, ContourPlot *p,
                       QPainter *painter, const QRectF &rect)
{
    if (p == 0)
        return;
    p->updateAspectRatioForRect(rect);
    p->m_suspendAspect = true;          // the render must not rewrite the ranges
    renderer.render(p, painter, rect);
    p->m_suspendAspect = false;
}

textres SurfaceManager::Phase2(QList<rotationDef *> list, QList<wavefront *> inputs, int avgNdx , int Width, QPrinter &printer,
                               QStringList *standLines){
    QTextEdit *editor = new QTextEdit;

    QTextDocument *doc = editor->document();
    textres results;

    cv::Mat xastig = cv::Mat::zeros(list.size(), 1, numType);
    cv::Mat yastig = cv::Mat::zeros(list.size(), 1, numType);
    cv::Mat standxastig = cv::Mat::zeros(list.size(), 1, numType);
    cv::Mat standyastig = cv::Mat::zeros(list.size(), 1, numType);
    cv::Mat standastig = cv::Mat::zeros(list.size(), 1, numType);
    QVector<cv::Mat> standwfs;
    QVector<double> astigMag;
    std::vector<double> standComaX, standComaY;   // for the ARStand footer lines

    int Height = Width;

    QImage contour(Width , Height, QImage::Format_ARGB32 );

    results.Edit = editor;
    editor->resize(Width * 1.2, Height);
    doc->setPageSize(printer.pageLayout().paintRectPixels(printer.resolution()).size());

    cv::Mat standavg = cv::Mat::zeros(inputs[0]->workData.size(), numType);
    cv::Mat standavgZernMat = cv::Mat::zeros(inputs[0]->workData.size(), numType);
    double mirrorXaverage = 0;
    double mirrorYAverage = 0;
    double maxXastig = 0;
    double maxYastig = 0;
    m_ignoreInverse = true;
    for (int i = 0; i < list.size(); ++i){
        // rotate the average to match the input
        QList<int> toRotate;
        toRotate.append(avgNdx);
        int ndx = m_wavefronts.size(); // index of result of rotation
        m_surface_finished = false;

        rotateThese(wrapAngle(-list[i]->angle),toRotate);  // use neg angle to rotate back to original input
        while(!m_surface_finished){qApp->processEvents();}
        m_surface_finished = false;
        subtract(inputs[i], m_wavefronts[ndx],false);
        ++ndx;      // now ndx point to the stand only wavefront
        while(!m_surface_finished){qApp->processEvents();}
        cv::Mat resized = m_wavefronts[ndx]->workData.clone();
        if (standavg.cols != m_wavefronts[ndx]->workData.cols || standavg.rows != m_wavefronts[ndx]->workData.rows){
            cv::resize(m_wavefronts[ndx]->workData, resized, cv::Size(standavg.cols, standavg.rows));
        }
        standavg += resized;
        //create contour of astig
        double xa = standxastig.at<double>(i,0) = m_wavefronts[ndx]->InputZerns[4];

        double ya = standyastig.at<double>(i,0) = m_wavefronts[ndx]->InputZerns[5];

        double mag = sqrt(xa * xa + ya * ya);
        standastig.at<double>(i,0) = mag;
        astigMag.push_back(sqrt(mag));
        if (m_wavefronts[ndx]->InputZerns.size() > 7){
            standComaX.push_back(m_wavefronts[ndx]->InputZerns[6]);
            standComaY.push_back(m_wavefronts[ndx]->InputZerns[7]);
        }
        QVector<int> zernsToUse;
        zernsToUse << 4 << 5;
        for (int ii = 9; ii < Z_TERMS; ++ii)
            zernsToUse << ii;

        cv::Mat m = computeWaveFrontFromZernikes(inputs[0]->data.cols,inputs[0]->data.rows,
                m_wavefronts[ndx]->InputZerns, zernsToUse );
        standavgZernMat += m;
        standwfs << m;
        double mirrorX = inputs[i]->InputZerns[4];
        double mirrorY = inputs[i]->InputZerns[5];
        xastig.at<double>(i,0) = mirrorX;
        mirrorXaverage += mirrorX;
        maxXastig = std::max(maxXastig,mirrorX);
        mirrorYAverage += mirrorY;
        maxYastig = std::max(maxYastig, mirrorY);
        yastig.at<double>(i,0) = mirrorY;
        qDebug() << "Mirror astigs " << mirrorX << mirrorY;
        QApplication::processEvents();
    }

    Circle fittedcircle1;
    Circle fittedcircle2;
    Circle fittedcircle;
    if (xastig.rows > 2){
        CircleData d(xastig.rows, xastig.ptr<double>(0), yastig.ptr<double>(0));
        fittedcircle1 = CircleFitByHyper(d);
    }


        double xmean = 0;
        double ymean = 0;
        for (int i = 0; i < xastig.rows; ++i){
            xmean += xastig.at<double>(i,0);
            ymean += yastig.at<double>(i,0);
        }
        double avgRadius = 0;
        for (int i = 0; i < list.size(); ++i){
            double xdel = xastig.at<double>(i,0) - xmean/xastig.rows;
            double ydel = yastig.at<double>(i,0) - ymean/xastig.rows;

            avgRadius += sqrt(xdel * xdel + ydel * ydel);
        }
        fittedcircle2 = Circle(xmean/xastig.rows, ymean/xastig.rows, avgRadius/xastig.rows );
        fittedcircle = fittedcircle2;

    fittedcircle = fittedcircle1;
    if (xastig.rows == 2 || fittedcircle1.r > 1.5 * fittedcircle2.r ){
        fittedcircle = fittedcircle2;
    }


    double smin,smax;
    cv::minMaxIdx(standavg,&smin, &smax);

    standavg /= list.size();

    cv::minMaxIdx(standavgZernMat,&smin, &smax);

    standavgZernMat = standavgZernMat/list.size();
    cv::minMaxIdx(standavgZernMat,&smin, &smax);

    cv::Scalar standMean,standStd;
    cv::Scalar standXMean,standXStd;
    cv::Scalar standYMean, standyStd;
    cv::meanStdDev(standastig,standMean,standStd);
    cv::meanStdDev(standxastig,standXMean,standXStd);
    cv::meanStdDev(standyastig,standYMean,standyStd);

    // The same numbers for the .wft footer (docs/wft-stand-info.md), waves on
    // the wavefront like the table below.  STD is the population one
    // (cv::meanStdDev), as in the report.
    if (standLines){
        auto num = [](double v){ return QString::number(v, 'f', 6); };
        const bool haveComa = (int)standComaX.size() == list.size();
        double cxm = 0., cym = 0., cxs = 0., cys = 0.;
        if (haveComa && !standComaX.empty()){
            for (size_t i = 0; i < standComaX.size(); ++i){ cxm += standComaX[i]; cym += standComaY[i]; }
            cxm /= standComaX.size(); cym /= standComaY.size();
            for (size_t i = 0; i < standComaX.size(); ++i){
                cxs += (standComaX[i] - cxm) * (standComaX[i] - cxm);
                cys += (standComaY[i] - cym) * (standComaY[i] - cym);
            }
            cxs = sqrt(cxs / standComaX.size()); cys = sqrt(cys / standComaY.size());
        }
        for (int i = 0; i < list.size(); ++i){
            *standLines << QString("ARStand phase2_stand %1 %2 %3 %4 %5")
                           .arg(num(list[i]->angle))
                           .arg(num(standxastig.at<double>(i,0))).arg(num(standyastig.at<double>(i,0)))
                           .arg(haveComa ? num(standComaX[i]) : QString("nan"))
                           .arg(haveComa ? num(standComaY[i]) : QString("nan"));
        }
        *standLines << QString("ARStand phase2_stand_mean %1 %2 %3 %4")
                       .arg(num(standXMean[0])).arg(num(standYMean[0]))
                       .arg(haveComa ? num(cxm) : QString("nan")).arg(haveComa ? num(cym) : QString("nan"));
        *standLines << QString("ARStand phase2_stand_std %1 %2 %3 %4 %5")
                       .arg(num(standXStd[0])).arg(num(standyStd[0]))
                       .arg(haveComa ? num(cxs) : QString("nan")).arg(haveComa ? num(cys) : QString("nan"))
                       .arg(num(standStd[0]));
        *standLines << QString("ARStand phase2_circle %1 %2 %3")
                       .arg(num(fittedcircle.a)).arg(num(fittedcircle.b)).arg(num(fittedcircle.r));
    }

    double ymin,standymin, ymax,standymax;
    double xmax,standxmax, xmin,standxmin;

    minMaxIdx(standxastig, &standxmin,&standxmax);
    minMaxIdx(standyastig, &standymin,&standymax);
    minMaxIdx(xastig, &xmin,&xmax);
    minMaxIdx(yastig, &ymin,&ymax);

    QwtPlot *pl1 = new QwtPlot();
    pl1->setCanvasBackground(QColor(240,240,240));
    QwtPlotGrid *grid = new QwtPlotGrid();
    grid->attach(pl1);
    grid->enableXMin(true);
    grid->enableYMin(true);
    grid->setMajorPen(Qt::darkGray, 1);
    grid->setMinorPen(Qt::gray, 1,Qt::DotLine);

    QwtPlotRenderer renderer;
    //renderer.setDiscardFlag( QwtPlotRenderer::DiscardBackground );
    renderer.setDiscardFlag( QwtPlotRenderer::DiscardCanvasBackground );
    renderer.setDiscardFlag( QwtPlotRenderer::DiscardCanvasFrame );
    renderer.setDiscardFlag(QwtPlotRenderer::DiscardLegend);
    QPainter painter( &contour );

    QString html = "<html><head/><body><h1>Test Stand Astig Analysis</h1>"
            "<h3>Stand induced astig at each rotation position:</h3>";
    html.append( "<table  style='ds margin-top:0px; margin-bottom:0px; margin-left:10px; margin-right:10px;'"
                 " width='70%' cellspacing='1' cellpadding='1'>"

                 "<tr><b><td>rotation angle</td><td>X astig</td><td>Y astig</td><td> magnitude</td><td>astig angle Degrees</td></b></tr>");
    double maxX = -1000;
    double minX =1000.;
    double maxY = -1000;
    double minY = 1000.;
    for (int i = 0; i < list.size(); ++i){
        double xval = standxastig.at<double>(i,0);
        double yval = standyastig.at<double>(i,0);
        maxX = std::max(maxX, xval);
        minX = std::min(minX, xval);
        maxY = std::max(maxY, yval);
        minY = std::min(minY, yval);

        double mag = sqrt(pow(xval,2) + pow(yval,2));



        html.append("<tr><td><align = 'right'> " + QString().number(list[i]->angle,'f',3 ) + "</td>" );
        html.append("<td>" + QString().number(xval,'f',3) + "</td>"
                    "<td>" + QString().number(yval,'f',3) + "</td>"
                    "<td>" + QString().number(mag,'f',3) + "</td>"
                    "<td>" + QString().number((180./ M_PI) * atan2(yval,xval)/2.,'f',1) + "</td></right></tr>");
        QApplication::processEvents();
    }
    html.append("<tr></b><td>MEAN</b></td><td>" + QString().number(fittedcircle.a,'f',3) + "</td><td>" +
                QString().number(fittedcircle.b,'f',3) + "</td><td>" + QString().number(sqrt(fittedcircle.a * fittedcircle.a + fittedcircle.b * fittedcircle.b),'f',3) + "</td></tr>");
    html.append("<tr><b><td><b>STD</b></td><td><ALIGN ='right'>" + QString().number(standXStd[0],'f',3) + "</td><td>" +
                QString().number(standyStd[0],'f',3) + "</td><td>" + QString().number(standStd[0],'f',3) + "</td></tr>");
    html.append("</table><br><p>The Table above shows the computed stand astig at each rotation.<br>"
                "If the variation for the astig values is small then "
                "The stand removal was good.  Idealy the STD (standard deviation) should be"
                " less than .1 which means less than .1 wave pv on the surface of the mirror"
                "</p>");


    int cnt = 0;
    QString imagesHtml = "<table  style='ds margin-top:0px; margin-bottom:0px; margin-left:0px; margin-right:0px;'"
                 " 'width='100%' cellspacing='2' cellpadding='0'>";

    mirrorXaverage /= list.size();
    mirrorYAverage /= list.size();
    QPolygonF mirrorAstigAtEachRotation;
    double mirrorAstigRadius =0;
    plotlineThruAstigs(pl1, xastig, yastig, list);
    QList<astigSample> samples;
    for (int i = 0; i < list.size(); ++i){
        if (cnt++ == 0)
            imagesHtml.append("<tr>");
        // make plot of stand astig
        QwtPlotCurve *curve = new QwtPlotCurve(QString().number(list[i]->angle));

        // 7..18 are the real colours; 19 is Qt::transparent, which made
        // the thirteenth rotation invisible.
        QColor color(Qt::GlobalColor( 7 + i%12 ) );
        QPen pen(color);
        curve->setPen(pen);
        curve->attach(pl1);
        QwtPlotMarker *standPoint = new QwtPlotMarker();
        standPoint->setSymbol(new QwtSymbol(QwtSymbol::Cross, color,color, QSize(11,11)));
        standPoint->setValue(QPointF(standxastig.at<double>(i,0), standyastig.at<double>(i,0)));
        standPoint->attach(pl1);
        QwtPlotMarker *m = new QwtPlotMarker();
        m->setSymbol(new QwtSymbol(QwtSymbol::Ellipse, color,color, QSize(7,7)));
        mirrorAstigAtEachRotation << QPointF(inputs[i]->InputZerns[4],inputs[i]->InputZerns[5]);
        double xdel = inputs[i]->InputZerns[4] - mirrorXaverage;
        double ydel = inputs[i]->InputZerns[5] - mirrorYAverage;
        double r = sqrt(xdel * xdel + ydel * ydel);
        mirrorAstigRadius += r;
        qDebug() << "radius" << r << inputs[i]->InputZerns[4] << inputs[i]->InputZerns[5];
        m->setYValue(inputs[i]->InputZerns[5]);
        m->setXValue(inputs[i]->InputZerns[4]);
        m->attach(pl1);

        // make contour plots of astig zernike terms of stand
        ContourPlot *cp = new ContourPlot();
        cp->m_zRangeMode = "Fractions of Wave";
        cp->contourWaveRangeChanged(inputs[0]->std* 3);
        wavefront * wf = new wavefront(*inputs[i]);
        wf->cloneMatricesFrom(*inputs[i]);


        wf->data = wf->workData = standwfs[i];
        cv::resize(inputs[i]->workMask, wf->mask, cv::Size(wf->data.cols, wf->data.rows));
        wf->workMask = wf->mask;

        cv::minMaxIdx(wf->data,&smin, &smax);

        cv::Scalar mean,std;
        cv::meanStdDev(wf->data,mean,std);
        wf->std = std[0];
        wf->useSANull = false;
        wf->min = smin;
        wf->max =  smax;
        wf->name = QString("%1").arg(list[i]->angle, 6, 'f', 2, QLatin1Char('0'));

        cp->setSurface(wf);
        cp->resize(Width,.8 * Height);
        // wf carries the STAND wavefront in data, but its InputZerns were
        // copied from the input and never recomputed, so the polar plot of
        // "test stand astig at each rotation" was drawing the astig of the
        // input instead.  The stand values are the ones worked out above.
        astigSample sample(wf->name, standxastig.at<double>(i,0), standyastig.at<double>(i,0));
        samples << sample;
        QSize s = cp->size();
        contour.fill( QColor( Qt::white ).rgb() );
        renderPlot( renderer, cp, &painter, QRectF(0,0,s.width(),s.height()) );

        QString imageName = QString("mydata://zern%1.png").arg(wf->name);
        imageName.replace("-","CCW");
        doc->addResource(QTextDocument::ImageResource,  QUrl(imageName), QVariant(contour));
        results.res.append (imageName);

        imagesHtml.append(QString("<td style=\"text-align: center;\"> ") + wf->name +  "<br><img src='" +imageName + "'><br></td>");

        if (cnt == 2){
            cnt = 0;
            imagesHtml.append("</tr>");
        }
        QApplication::processEvents();
    }

    mirrorAstigRadius /= list.size();
    imagesHtml.append("</table><p>");


    //display average of all stand zernwavefronts
    wavefront * wf2 = new wavefront(*inputs[0]);
    wf2->cloneMatricesFrom(*inputs[0]);
    wf2->data = wf2->workData = standavgZernMat ;
    cv::resize(inputs[0]->mask,wf2->mask, cv::Size(wf2->data.cols, wf2->data.rows));
    wf2->workMask = wf2->mask;
    cv::Scalar mean,std;
    cv::meanStdDev(wf2->data,mean,std);
    wf2->std = std[0];
    double mmin;
    double mmax;

    minMaxIdx(wf2->data, &mmin,&mmax);
    wf2->min = mmin;
    wf2->max = mmax;

    wf2->name = QString("Average Stand zernike based");
    ContourPlot *cp1 = new ContourPlot();

    cp1->setSurface(wf2);
    cp1->resize(Width, .8 * Height);
    QImage contour2(Width, Width, QImage::Format_ARGB32 );
    contour2.fill( QColor( Qt::white ).rgb() );
    QPainter painter2( &contour2 );

    renderer.setDiscardFlag(QwtPlotRenderer::DiscardLegend, false);
    // The rect has to have the same shape as the widget, otherwise the plot is
    // laid out again into a different aspect and the mirror comes out oval.
    renderPlot( renderer, cp1, &painter2, QRectF(0,0,Width,.8 * Height) );
    QString imageName = "mydata://StandContourZerns.png";
    doc->addResource(QTextDocument::ImageResource,  QUrl(imageName), QVariant(contour2));

    wf2->data = wf2->workData = standavg;
    wf2->useSANull = false;
    wf2->name = QString("Average Stand effects.");
    wf2->dirtyZerns = true;
    wf2->wasSmoothed = false;
    makeMask(wf2);
    generateSurfacefromWavefront(wf2);
    m_ignoreInverse = false;
    m_standAvg = wf2;
    cp1->setSurface(wf2);
    // Same size as the zernike based contour beside it: the two are printed
    // next to each other and used to come out at different sizes, and the
    // change of widget size behind the axis ranges left this one oval.
    cp1->resize(Width, .8 * Height);

    contour2.fill( QColor( Qt::white ).rgb() );
    renderPlot( renderer, cp1, &painter2, QRectF(0,0,Width,.8 * Height) );
    cp1->m_zRangeMode = "Auto"; // restore contour plot to auto scaling.
    imageName = QString("mydata://StandContourMat.png");
    doc->addResource(QTextDocument::ImageResource,  QUrl(imageName), QVariant(contour2));



    pl1->insertLegend( new QwtLegend() , QwtPlot::TopLegend);
    pl1->setAxisTitle( QwtPlot::yLeft, "Y astig" );
    pl1->setAxisTitle(QwtPlot::xBottom, "X astig");
    //  ...a vertical line at 0...
    QwtPlotMarker *muY = new QwtPlotMarker();
    muY->setLineStyle( QwtPlotMarker::VLine );
    muY->setLinePen( Qt::black, 0, Qt::DashDotLine );
    muY->setXValue( 0.);
    muY->attach( pl1);
    //  ...a horizontal line at 0...
    QwtPlotMarker *mux = new QwtPlotMarker();
    mux->setLineStyle( QwtPlotMarker::HLine );
    mux->setLinePen( Qt::black, 0, Qt::DashDotLine );

    mux->setYValue( 0.);
    mux->attach( pl1);
    // plot the mean
    QwtPlotMarker *meanMark = new QwtPlotMarker();
    meanMark->setSymbol(new QwtSymbol(QwtSymbol::Star1,QColor(255,255,255), QColor(0,0,0), QSize(15,15)));
    meanMark->setLabel(QString("stand Mean astig") );

    meanMark->setLabelAlignment( Qt::AlignTop );

    meanMark->attach(pl1);
    double mirrorXastig = 0;
    double mirrorYastig = 0;
    int count = mirrorAstigAtEachRotation.size();
    for (int i = 0; i < count; ++i){
        mirrorXastig += mirrorAstigAtEachRotation[i].rx();
        mirrorYastig += mirrorAstigAtEachRotation[i].ry();
    }
    mirrorXastig /= count;
    mirrorYastig /= count;

    QPolygonF stdCircle;
    double SE = standStd[0]/sqrt(standastig.rows);
    for (double rho = 0; rho <= 2 * M_PI; rho += M_PI/32.){
        stdCircle << QPointF(standXMean[0]+SE * cos(rho),standYMean[0] + SE * sin(rho));
    }

    QwtPlotCurve *curveStandStd = new QwtPlotCurve("Standard Error");
    curveStandStd->setPen(Qt::darkYellow,3,Qt::DotLine );
    curveStandStd->setSamples(stdCircle);
    //curveStandStd->attach(pl1);

    // draw average astig radius circule around points.
    meanMark->setValue(wf2->InputZerns[4], wf2->InputZerns[5]);
    QwtPlotCurve *curveAvgMirror = new QwtPlotCurve("Mirror Astig Circle");
    stdCircle.clear();
    for (double rho = 0; rho <= 2 * M_PI; rho += M_PI/32.){
        //stdCircle << QPointF(mirrorXastig+mirrorAstigRadius * cos(rho), mirrorYastig + mirrorAstigRadius * sin(rho));
        stdCircle << QPointF(fittedcircle.a+fittedcircle.r * cos(rho), fittedcircle.b + fittedcircle.r * sin(rho));

    }

    // Axis range is the bounding box of what is actually drawn - the stand
    // crosses, the mirror dots and the green circle - and not a range forced
    // to be symmetric about the origin.  The old range was built from the mean
    // mirror point and the mean radius, so the fitted circle could fall
    // outside it, and a stand astig well away from zero squeezed the whole
    // picture into a corner.  Both axes keep the same span so that the circle
    // is drawn as a circle.
    double bxmin = 1e30, bxmax = -1e30, bymin = 1e30, bymax = -1e30;
    for (int i = 0; i < list.size(); ++i){
        bxmin = std::min(bxmin, standxastig.at<double>(i,0));
        bxmax = std::max(bxmax, standxastig.at<double>(i,0));
        bymin = std::min(bymin, standyastig.at<double>(i,0));
        bymax = std::max(bymax, standyastig.at<double>(i,0));
    }
    for (int i = 0; i < mirrorAstigAtEachRotation.size(); ++i){
        bxmin = std::min(bxmin, mirrorAstigAtEachRotation[i].x());
        bxmax = std::max(bxmax, mirrorAstigAtEachRotation[i].x());
        bymin = std::min(bymin, mirrorAstigAtEachRotation[i].y());
        bymax = std::max(bymax, mirrorAstigAtEachRotation[i].y());
    }
    bxmin = std::min(bxmin, std::min(fittedcircle.a - fittedcircle.r, minX));
    bxmax = std::max(bxmax, std::max(fittedcircle.a + fittedcircle.r, maxX));
    bymin = std::min(bymin, std::min(fittedcircle.b - fittedcircle.r, minY));
    bymax = std::max(bymax, std::max(fittedcircle.b + fittedcircle.r, maxY));
    bxmin = std::min(bxmin, mirrorXastig - mirrorAstigRadius);
    bxmax = std::max(bxmax, mirrorXastig + mirrorAstigRadius);
    bymin = std::min(bymin, mirrorYastig - mirrorAstigRadius);
    bymax = std::max(bymax, mirrorYastig + mirrorAstigRadius);

    double cx = 0.5 * (bxmin + bxmax);
    double cy = 0.5 * (bymin + bymax);
    double half = 0.5 * std::max(bxmax - bxmin, bymax - bymin) * 1.15;
    if (half < 1.e-6)
        half = 0.05;
    // Equal spans alone are not enough for the fitted circle to be drawn as a
    // circle - the canvas is wider than it is tall once the legend and the
    // labels have taken their share, so the wider axis needs the wider span.
    double halfX = half, halfY = half;
    // The widget has to be at its final size before its canvas is worth
    // measuring - reading it earlier gave a ratio from a layout that had not
    // happened yet, and the fitted circle came out an egg.
    pl1->resize(1.5 * Width, 1.5 * Width);
    pl1->replot();
    QWidget *pl1canvas = pl1->canvas();
    if (pl1canvas != 0 && pl1canvas->width() > 20 && pl1canvas->height() > 20){
        double ar = (double)pl1canvas->width() / pl1canvas->height();
        if (ar > 1.)
            halfX = half * ar;
        else if (ar > 0.05)
            halfY = half / ar;
    }
    pl1->setAxisScale(QwtPlot::xBottom, cx - halfX, cx + halfX);
    pl1->setAxisScale(QwtPlot::yLeft,   cy - halfY, cy + halfY);
    QColor color(Qt::green);
    QPen pen(color,3);
    curveAvgMirror->setPen(pen);
    curveAvgMirror->setSamples(stdCircle);
    curveAvgMirror->attach(pl1);
    pl1->resize(1.5 * Width,1.5 * Width);
    pl1->replot();

    QImage contour3(1.5 * Width, 1.5 * Width , QImage::Format_ARGB32 );
    contour3.fill( QColor( Qt::white ).rgb() );
    QPainter painter3( &contour3 );

    renderer.setDiscardFlag(QwtPlotRenderer::DiscardLegend, false);
    renderer.render( pl1, &painter3, QRect(0,0,1.5  * Width,1.5 * Width) );

    imageName = QString("mydata://plot.png");
    doc->addResource(QTextDocument::ImageResource,  QUrl(imageName), QVariant(contour3));
    results.res.append (imageName);
    html.append("<p> <img src='" + imageName + "' /></p>");
    html.append("<p font-size:12pt> The plot above shows the astig of each input file plotted as colored dots."
                "The large green circle is the average distance all these points are from the center."
                "For it to be meaningful you should have pairs of rotations at both 0-90 and 45-135."
                "That is 90 deg pairs for some angles at 45 deg of 0 deg.<br>"
                " In a perfect world each dot would have be on the circle. "
                " If any dots are far from the circle look for a problem at that rotation angle.</p>"
               "<p font-size:12pt>It shows the stand only astig ploted as plus signs.<br>"
               "The mean value of test stand only astig is plotted as a large star. It and the center of the green circle should be the same.<br>"
                "There is a circle around the mean value that is the standard error of the mean. Its diameter represents the "
                "variabilty of the mean.</p>"
                "<p font-size:12pt>If the variation for the astig values is small then "
                "The stand removal was good.  Idealy the STD (standard deviation) should be"
                " less than .1 which means less than .1 wave pv on the surface of the mirror"
                "<br>The colored plus signs are what is calculated for test stand induced astig."
                "at each rotation angle.</p><br>The plot below is a polar plot of each rotations test stand astig."
                "The ideal would be they are all the same magnitude and angle. If any one is much different than the rest then the astig removal may not be good.");
            astigPolargraph *polar = new astigPolargraph(samples);
            polar->hideHoverHelp();
            polar->setWindowFlags(Qt::Dialog | Qt::CustomizeWindowHint | Qt::WindowTitleHint);
            polar->resize(Width * 2, 2 *  Width);
            QImage polarImage(2 * Width, 2 * Width , QImage::Format_ARGB32 );
            polarImage.fill( QColor( Qt::white ).rgb() );
            QPainter painterPolar( &polarImage );


            polar->render(  &painterPolar);
            delete polar;
            imageName = QString("mydata://polarplot.png");
            doc->addResource(QTextDocument::ImageResource,  QUrl(imageName), QVariant(polarImage));
            results.res.append (imageName);
            html.append("<p> <img src='" + imageName + "' /></p>");

                html.append("<table><tr><td><img src='mydata://StandContourZerns.png' /></td><td><img src='mydata://StandContourMat.png' /></td></tr></table>"
                "<p style=\"page-break-before:always\"; font-size:12pt>The contours above are the average system induced forces derived from the average of all rotations.<br>"
                "The left contour is based on the zernike values and the contour on the right is based on the wavefront.</p>");



    html.append( "<p style=\"page-break-before:always\"; font-size:12pt>The contour plots below are of what is beleived to be test stand only induced errors at each rotation. "
                "Check that they are similar at each rotation.  If not then maybe "
                "stand (system) induced error is not same at each rotation then the stand removal is not reliable. "
                "However it is unlikely that they will all look exactly the same.</p>");




    html.append(imagesHtml);
    html.append("</body></html>");
    editor->setHtml(html);
    return results;
}


// The Zernike terms the RMS metric leaves out right now, as "0,1,2,3,8"
// (a trailing "d" when the defocus slider replaces term 3).  Stored with a
// noise estimate so the report can tell when the metric has changed since.
static QString metricRemovedTerms(surfaceAnalysisTools *tools){
    QStringList t;
    for (int z = 0; z < Z_TERMS && z < (int)zernEnables.size(); ++z)
        if (!zernEnables[z])
            t << QString::number(z);
    QString r = t.join(",");
    if (tools && tools->m_useDefocus)
        r += "d";
    return r;
}

// Noise of a rotation average.  Each rotation is modelled as
//
//     wf_a = R_a(Mirror) + Stand + noise_a
//
// Mirror is the average itself (the counter rotated inputs averaged) and
// Stand the average of wf_a - R_a(Mirror), so whatever is left in noise_a
// repeats neither with the mirror nor with the stand.  Its RMS is taken the
// way the metric takes the RMS of the average: same terms nulled.  Fitting
// Mirror and Stand uses up two of the N degrees of freedom, hence
// sigma = sqrt(sum(rms^2)/(N-2)); the average holds sigma/sqrt(N).
//
// Smoothing the result afterwards takes part of the noise with it, so sigma
// is also worked out for each Gaussian blur and each Zernike smoothing order
// the user might apply later, together with the RMS of the average under the
// same smoothing (that is what tells the report which entry applies and
// whether the wavefront is still the one the estimate was made for).
//
// Rotationally symmetric errors (of the Bath interferometer itself, null, RoC) end up in
// Stand and Mirror alike and cannot be seen here at all.
void SurfaceManager::computeRotationNoise(const QList<wavefront *> &inputs, const std::vector<double> &anglesDeg,
                                          wavefront *avg, const QString &dropped){
    RotationNoise rn;
    avg->rotationNoise = rn;
    const int N = inputs.size();
    if (N < 4 || (int)anglesDeg.size() != N || mirrorDlg::get_Instance()->isEllipse())
        return;
    for (int i = 0; i < N; ++i)
        if (inputs[i]->data.size() != avg->data.size())
            return;

    mirrorDlg *md = mirrorDlg::get_Instance();
    zernikeProcess &zp = *zernikeProcess::get_Instance();

    // The average with the metric terms nulled but not blurred.  Done first:
    // the nulling uses the Zernike grid of the wavefront it is given.
    cv::Mat avgNulled = zp.null_unwrapped(*avg, avg->InputZerns, zernEnables, 0, Z_TERMS);

    // The average and its outer mask, as rotateThese() hands them to rotate().
    wavefront mirror;
    mirror.data = avg->data;
    mirror.m_outside = avg->m_outside;
    mirror.m_inside = avg->m_inside;
    makeMask(&mirror, false);
    cv::Mat_<uint8_t> outerMask = mirror.mask.clone();
    makeMask(&mirror, true);
    cv::Mat valid = mirror.mask.clone();
    cutToWorkingArea(valid, mirror);      // the annulus, as the metrics

    // rotate(wf, mask, angle) is what counter rotated input i, so -angle
    // turns the mirror back to where it sat for that measurement.
    std::vector<cv::Mat> rotMirror(N);
    cv::Mat stand = cv::Mat::zeros(avg->data.size(), CV_64F);
    for (int i = 0; i < N; ++i){
        rotMirror[i] = rotate(&mirror, outerMask, -wrapAngle(anglesDeg[i]));
        cv::Mat ok;
        cv::bitwise_and(cv::Mat(inputs[i]->data != 0.), cv::Mat(rotMirror[i] != 0.), ok);
        cv::bitwise_and(valid, ok, valid);
        stand += cv::Mat(inputs[i]->data) - rotMirror[i];
    }
    stand /= N;
    if (cv::countNonZero(valid) < 100)
        return;
    cv::Mat invalid;
    cv::bitwise_not(valid, invalid);

    // Noise maps with the metric terms nulled.
    std::vector<cv::Mat> noise(N);
    std::vector<double> rms(N);
    double sumSq = 0.;
    for (int i = 0; i < N; ++i){
        cv::Mat n = cv::Mat(inputs[i]->data) - rotMirror[i] - stand;
        // Zero is "no data" to the Zernike fit and the nulling.
        n.setTo(0., invalid);

        wavefront t;
        t.data = n;
        t.m_outside = avg->m_outside;
        t.m_inside = avg->m_inside;
        t.mask = valid.clone();
        t.workMask = valid.clone();
        t.useSANull = false;      // the null is the same in every rotation and is gone
        zp.unwrap_to_zernikes(t);
        std::vector<double> z = t.InputZerns;
        if (m_surfaceTools->m_useDefocus && z.size() > 3)
            z[3] = m_surfaceTools->m_defocus;   // so the slider does not add defocus to the noise
        noise[i] = zp.null_unwrapped(t, z, zernEnables, 0, Z_TERMS);
        cv::Scalar mean, sd;
        cv::meanStdDev(noise[i], mean, sd, valid);
        rms[i] = sd.val[0] * md->lambda;
        sumSq += rms[i] * rms[i];
    }
    auto sigmaOf = [N](double sumOfSquares){ return sqrt(sumOfSquares / (N - 2.)); };

    std::vector<double> sorted = rms;
    std::sort(sorted.begin(), sorted.end());
    double median = (N % 2) ? sorted[N/2] : 0.5 * (sorted[N/2 - 1] + sorted[N/2]);

    rn.n = N;
    rn.sigmaNm = sigmaOf(sumSq);
    rn.floorNm = rn.sigmaNm / sqrt((double)N);
    {
        cv::Scalar mean, sd;
        cv::meanStdDev(avgNulled, mean, sd, avg->workMask);
        rn.rmsNm = sd.val[0] * md->lambda;
    }
    rn.removed = metricRemovedTerms(m_surfaceTools);
    rn.dropped = dropped;
    for (int i = 0; i < N; ++i){
        rn.angles.push_back(anglesDeg[i]);
        rn.residualNm.push_back(rms[i]);
        // A plain residual spread of a few tens of percent is normal; one
        // and a half times the median means this rotation saw a different
        // stand or mirror support than the others.
        rn.deviating.push_back(rms[i] > 1.5 * median);
    }

    // Gaussian blur, exactly as generateSurfacefromWavefront() applies it
    // (the blur setting is a whole percent of the diameter).
    const int blurs[] = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 20};
    for (int gb : blurs){
        int gaussianRad = 2 * avg->m_outside.m_radius * gb * .01;
        gaussianRad &= 0xfffffffe;
        ++gaussianRad;
        double s = 0.;
        cv::Mat blurred;
        for (int i = 0; i < N; ++i){
            CropGaussianBlur(noise[i], blurred, gaussianRad, avg->m_outside, workingInside(*avg));
            cv::Scalar mean, sd;
            cv::meanStdDev(blurred, mean, sd, valid);
            s += pow(sd.val[0] * md->lambda, 2);
        }
        CropGaussianBlur(avgNulled, blurred, gaussianRad, avg->m_outside, workingInside(*avg));
        cv::Scalar mean, sd;
        cv::meanStdDev(blurred, mean, sd, avg->workMask);
        rn.blurPct.push_back(gb);
        rn.blurSigmaNm.push_back(sigmaOf(s));
        rn.blurRmsNm.push_back(sd.val[0] * md->lambda);
        QApplication::processEvents();
    }

    // Zernike smoothing (Tools - Smooth current wave front) keeps only the
    // terms up to the chosen order.  The terms are close to orthogonal, so a
    // least squares fit on a sub sampled grid tells how much of each map
    // survives; one Gram matrix serves every order, the lower orders being
    // the leading block of it.  Circular apertures only: an annulus uses a
    // different set of polynomials.
    if (!md->m_useAnnular){
        const int maxOrder = 30;
        const int savedTerms = zp.getNumberOfTerms();
        const int savedOrder = 2 * (qRound(sqrt((double)savedTerms)) - 1);
        std::vector<double> rho, theta;
        std::vector<int> px, py;
        const double cx = avg->m_outside.m_center.x();
        const double cy = avg->m_outside.m_center.y();
        const double rad = avg->m_outside.m_radius;
        const int step = qMax(1, avg->data.cols / 160);
        for (int y = 0; y < avg->data.rows; y += step)
            for (int x = 0; x < avg->data.cols; x += step){
                if (valid.at<uchar>(y,x) == 0 || avg->workMask.at<uchar>(y,x) == 0)
                    continue;
                double ux = (x - cx) / rad;
                double uy = (y - cy) / rad;
                double r = sqrt(ux * ux + uy * uy);
                if (r > 1.)
                    continue;
                rho.push_back(r);
                theta.push_back(atan2(uy, ux));
                px.push_back(x);
                py.push_back(y);
            }
        const int P = rho.size();
        if (P > 1000){
            // zpmC fills m_norms up to this order; setMaxOrder also resizes
            // the global enables, which are put back exactly as they were.
            const std::vector<bool> savedEnables = zernEnables;
            zp.setMaxOrder(maxOrder);
            arma::mat Z = zp.zpmC(arma::rowvec(rho), arma::rowvec(theta), maxOrder);
            zp.setMaxOrder(savedOrder);
            zernEnables = savedEnables;
            arma::mat G = Z.t() * Z;
            arma::rowvec colSum = arma::sum(Z, 0);

            // RMS of the fit of map m to the terms of order <= order, with the
            // metric terms left out the way the metric leaves them out.
            auto smoothedRms = [&](const cv::Mat &m, int order){
                const int T = (order / 2 + 1) * (order / 2 + 1);
                arma::vec v(P);
                for (int k = 0; k < P; ++k)
                    v(k) = m.at<double>(py[k], px[k]);
                arma::vec b = Z.cols(0, T - 1).t() * v;
                arma::vec c;
                if (!arma::solve(c, G.submat(0, 0, T - 1, T - 1), b))
                    return -1.;
                for (int k = 0; k < T && k < (int)zernEnables.size() && k < Z_TERMS; ++k)
                    if (!zernEnables[k])
                        c(k) = 0.;
                double meanSq = arma::as_scalar(c.t() * G.submat(0, 0, T - 1, T - 1) * c) / P;
                double mean = arma::as_scalar(colSum.cols(0, T - 1) * c) / P;
                return sqrt(qMax(0., meanSq - mean * mean)) * md->lambda;
            };

            for (int order = 12; order <= maxOrder; order += 2){
                double s = 0.;
                bool ok = true;
                for (int i = 0; i < N && ok; ++i){
                    double r = smoothedRms(noise[i], order);
                    ok = r >= 0.;
                    s += r * r;
                }
                double ra = smoothedRms(avgNulled, order);
                if (!ok || ra < 0.)
                    continue;
                rn.zernOrder.push_back(order);
                rn.zernSigmaNm.push_back(sigmaOf(s));
                rn.zernRmsNm.push_back(ra);
            }
        }
    }

    rn.valid = rn.sigmaNm > 0.;
    avg->rotationNoise = rn;
}

// How far each rotation of a rotation average is from the others, to decide
// whether it is worth measuring again.  For every rotation: its noise
// residual, that as a multiple of the median, what it adds to the average
// (residual / N), the noise floor the average would have if this rotation
// were a typical one (median residual) and the Strehl that would give.  The
// surface itself is taken as sqrt(rms^2 - floor^2) and the floor added back
// on, so the Strehl is what the next measurement would be expected to show.
// Worth measuring again only when far out (2.5 x the median: something was
// different that time).  A merely noticeable rotation is left alone: on
// AR2615 measuring 0 and 180 deg (1.6x, 2.0x) again would have moved the
// Strehl by less than 0.001, and leaving them out did more harm than good.
struct RotationDeviation {
    double angle, residualNm, ratio, addsNm, floorIfTypicalNm, rmsIfTypicalNm, strehlIfTypical;
    bool worth;
};
static double strehlOfNm(double rmsNm){ return exp(-pow(2. * M_PI * rmsNm / outputLambda, 2)); }
static std::vector<RotationDeviation> rotationDeviations(const RotationNoise &rn, double &strehlNow){
    std::vector<RotationDeviation> out;
    const int N = rn.n;
    if (!rn.valid || N < 4 || (int)rn.residualNm.size() != N || (int)rn.angles.size() != N)
        return out;
    std::vector<double> sorted = rn.residualNm;
    std::sort(sorted.begin(), sorted.end());
    const double med = (N % 2) ? sorted[N/2] : 0.5 * (sorted[N/2 - 1] + sorted[N/2]);
    double sumSq = 0.;
    for (double r : rn.residualNm)
        sumSq += r * r;
    const double surfaceSq = qMax(0., rn.rmsNm * rn.rmsNm - rn.floorNm * rn.floorNm);
    strehlNow = strehlOfNm(rn.rmsNm);
    for (int i = 0; i < N; ++i){
        RotationDeviation d;
        d.angle = rn.angles[i];
        d.residualNm = rn.residualNm[i];
        d.ratio = (med > 0.) ? d.residualNm / med : 0.;
        d.addsNm = d.residualNm / N;
        d.floorIfTypicalNm = sqrt(qMax(0., sumSq - d.residualNm * d.residualNm + med * med) / (N - 2.)) / sqrt((double)N);
        d.rmsIfTypicalNm = sqrt(surfaceSq + d.floorIfTypicalNm * d.floorIfTypicalNm);
        d.strehlIfTypical = strehlOfNm(d.rmsIfTypicalNm);
        d.worth = d.ratio >= 2.5;
        out.push_back(d);
    }
    return out;
}

// Wizard only - see the fhtml markers.
static QString rotationDeviationTable(const RotationNoise &rn){
    double strehlNow = 0.;
    std::vector<RotationDeviation> dev = rotationDeviations(rn, strehlNow);
    if (dev.empty())
        return QString();
    // How much of the measured RMS is noise at all: when it is little, no
    // rotation measured again can change much.
    const double share = (rn.rmsNm > 0.) ? qMin(1., pow(rn.floorNm / rn.rmsNm, 2)) : 0.;
    QString shareText = (share < 0.25) ? QString("minor - measuring again will hardly change the result")
                      : (share < 0.6)  ? QString("noticeable")
                                       : QString("dominant - better measurements would show a better mirror, "
                                                 "although the Strehl may still hardly move");
    QString t = QString("<h3>How much does each rotation deviate?</h3>"
                        "<p>The average now: RMS <b>%1 nm</b>, noise floor <b>%2 nm</b>, Strehl <b>%3</b> "
                        "at %4 nm (no smoothing).<br>"
                        "Noise is <b>%5%</b> of the measured RMS squared: %6.<br>"
                        "A rotation up to 1.5 x the median is normal scatter, 1.5 - 2.5 x noticeable, above "
                        "2.5 x far out (something was different that time: the mirror sat differently, "
                        "was not settled, vibration). The \"if typical\" columns are what measuring that "
                        "rotation again would gain at best. Measuring again is advised only for a rotation "
                        "that is far out.</p>"
                        "<table border='1' cellspacing='2' cellpadding='2'>"
                        "<tr><td><b>rotation</b></td><td><b>residual, nm</b></td><td><b>x median</b></td>"
                        "<td><b>adds to the average, nm</b></td><td><b>noise floor if typical, nm</b></td>"
                        "<td><b>RMS if typical, nm</b></td>"
                        "<td><b>Strehl if typical</b></td><td><b>measure again?</b></td></tr>")
            .arg(rn.rmsNm, 0, 'f', 2).arg(rn.floorNm, 0, 'f', 2).arg(strehlNow, 0, 'f', 4).arg(outputLambda, 0, 'f', 0)
            .arg(100. * share, 0, 'f', 0).arg(shareText);
    for (const RotationDeviation &d : dev){
        QString how = (d.ratio < 1.5) ? QString("normal")
                    : (d.ratio < 2.5) ? QString("noticeable")
                                      : QString("<font color='red'>far out</font>");
        // the column heading asks "measure again?", so the answer can be short
        QString advice = d.worth ? QString("<b>worth it</b>") : QString("not needed");
        t += QString("<tr><td>%1</td><td>%2</td><td>%3 (%4)</td><td>%5</td><td>%6</td><td>%7 (%8%)</td>"
                     "<td>%9 (%10%11)</td><td>%12</td></tr>")
                .arg(d.angle, 0, 'f', 1).arg(d.residualNm, 0, 'f', 2).arg(d.ratio, 0, 'f', 2).arg(how)
                .arg(d.addsNm, 0, 'f', 2).arg(d.floorIfTypicalNm, 0, 'f', 2)
                .arg(d.rmsIfTypicalNm, 0, 'f', 2)
                .arg(rn.rmsNm > 0. ? 100. * (d.rmsIfTypicalNm / rn.rmsNm - 1.) : 0., 0, 'f', 0)
                .arg(d.strehlIfTypical, 0, 'f', 4).arg(d.strehlIfTypical >= strehlNow ? "+" : "")
                .arg(d.strehlIfTypical - strehlNow, 0, 'f', 4).arg(advice);
    }
    t += "</table>";
    return t;
}

// The stand fitted by fitStandZernikes() as a map on the pixels of one input, to be
// taken off its data.  computeWaveFrontFromZernikes() did this before and was wrong
// for it in three ways:
//  - it centred the map on (cols-1)/2 in integers (319 for 640 px, the data at 319.5);
//  - with annular Zernikes the coefficients are of the annular polynomials (zapm),
//    but the map was drawn with the ordinary ones: on a 47.2% annulus astigmatism and
//    trefoil came out 13% too large and coma with another radial shape;
//  - it left out every term the user has unchecked, so with coma unchecked the stand
//    coma was not removed at all.
// AR2634 (stand astig 0.50, coma 0.28 waves): 0.10 waves rms wrong per direction with
// coma unchecked (0.03 with it), 0.065 waves rms of it left in an average of 4
// directions 45 deg apart; 8 directions average it out.
static cv::Mat standMapFromZernikes(const wavefront &wf, const std::vector<double> &zerns,
                                    const QVector<int> &terms)
{
    cv::Mat map = cv::Mat::zeros(wf.data.rows, wf.data.cols, CV_64F);
    const double cx = wf.m_outside.m_center.x();
    const double cy = wf.m_outside.m_center.y();
    const double R = wf.m_outside.m_radius;
    if (R <= 0 || terms.isEmpty())
        return map;
    int maxTerm = 0;
    for (int z : terms)
        maxTerm = std::max(maxTerm, z);
    if (maxTerm >= (int)zerns.size())
        return map;

    std::vector<double> rv, tv;
    std::vector<int> xs, ys;
    for (int y = 0; y < map.rows; ++y)
        for (int x = 0; x < map.cols; ++x){
            const double ux = (x - cx) / R, uy = (y - cy) / R;
            const double rho = std::sqrt(ux * ux + uy * uy);
            if (rho > 1.)
                continue;
            rv.push_back(rho);
            tv.push_back(std::atan2(uy, ux));
            xs.push_back(x);
            ys.push_back(y);
        }
    if (rv.empty())
        return map;

    mirrorDlg *md = mirrorDlg::get_Instance();
    const double eps = md->m_useAnnular ? md->annularObsPercentClear() : 0.;
    if (eps > 0.){
        // the same basis the coefficients were fitted with (zernikeProcess: zapm(..., 12))
        arma::mat Z = zapm(arma::vec(rv), arma::vec(tv), eps, 12);
        if ((int)Z.n_cols <= maxTerm)
            return map;
        for (size_t i = 0; i < rv.size(); ++i){
            double s = 0.;
            for (int z : terms)
                s += zerns[z] * Z(i, z);
            map.at<double>(ys[i], xs[i]) = s;
        }
    }
    else {
        for (size_t i = 0; i < rv.size(); ++i){
            zernikePolar zp(rv[i], tv[i], maxTerm + 1);
            double s = 0.;
            for (int z : terms)
                s += zerns[z] * zp.zernike(z);
            map.at<double>(ys[i], xs[i]) = s;
        }
    }
    return map;
}

// Gaussian blur of src over the pixels of mask only (normalized convolution).
static cv::Mat maskedGaussian(const cv::Mat &src, const cv::Mat &mask8, double sigma){
    cv::Mat m;
    mask8.convertTo(m, CV_64F, 1. / 255.);
    cv::Mat num = src.mul(m), den;
    cv::GaussianBlur(num, num, cv::Size(0, 0), sigma);
    cv::GaussianBlur(m, den, cv::Size(0, 0), sigma);
    cv::Mat safeDen = cv::max(den, 1e-9);
    cv::Mat out = num / safeDen;
    return out;
}

// Spots that are fixed to the camera (the reflection of the laser, dust on the
// optics) stay at one place in every rotation, so after counter rotation each
// lands on a different place of the mirror; the mirror itself is at the same
// place in all of them.  A spot is therefore a local outlier of ONE rotation
// against the others.  Found as |highpass - median of the highpasses| > 5
// sigma (robust), at least ~30 px, away from the rim; inside it the rotation
// takes the mean of the others plus its own smooth offset from them (so its
// piston/tilt stay its own - see the comment in average()).
// Checked in Python on AR2629 (4 rotations, max of the high pass of the
// average 0.104 -> 0.025 wave), AR2609, AR2610, AR2615 (8): only the spots
// change.  Needs at least 3 rotations.  Returns one line per rotation.
static QStringList removeRotationOutliers(QList<wavefront *> &wfs, const QStringList &names){
    QStringList report;
    const int N = wfs.size();
    if (N < 3)
        return report;
    const cv::Size sz = wfs[0]->data.size();
    for (wavefront *wf : wfs)
        if (wf->data.size() != sz || wf->workMask.size() != sz || wf->data.type() != CV_64F)
            return report;

    // pixels every rotation has
    cv::Mat M = cv::Mat(sz, CV_8U, cv::Scalar(255));
    for (wavefront *wf : wfs){
        cv::bitwise_and(M, wf->workMask, M);
        cv::Mat has = (wf->data != 0.);
        cv::bitwise_and(M, has, M);
    }
    const double R = wfs[0]->m_outside.m_radius;
    if (R < 20.)
        return report;
    const double scale = R / 319.5;           // tuned on 640 px wavefronts
    cv::Mat inner = cv::Mat::zeros(sz, CV_8U);
    cv::circle(inner, cv::Point(qRound(wfs[0]->m_outside.m_center.x()), qRound(wfs[0]->m_outside.m_center.y())),
               qRound(0.95 * R), cv::Scalar(255), -1);
    cv::bitwise_and(inner, M, inner);

    std::vector<cv::Mat> hp(N);
    for (int i = 0; i < N; ++i){
        hp[i] = wfs[i]->data - maskedGaussian(wfs[i]->data, M, 12. * scale);
        hp[i].setTo(0., M == 0);
    }
    // per pixel median of the high passes
    cv::Mat med = cv::Mat::zeros(sz, CV_64F);
    std::vector<double> v(N);
    for (int y = 0; y < sz.height; ++y){
        const uchar *mp = M.ptr<uchar>(y);
        double *md = med.ptr<double>(y);
        for (int x = 0; x < sz.width; ++x){
            if (!mp[x]) continue;
            for (int i = 0; i < N; ++i) v[i] = hp[i].at<double>(y, x);
            std::sort(v.begin(), v.end());
            md[x] = (N % 2) ? v[N / 2] : 0.5 * (v[N / 2 - 1] + v[N / 2]);
        }
    }
    std::vector<cv::Mat> dev(N);
    std::vector<double> absDev;
    for (int i = 0; i < N; ++i){
        dev[i] = hp[i] - med;
        for (int y = 0; y < sz.height; ++y){
            const uchar *ip = inner.ptr<uchar>(y);
            const double *dp = dev[i].ptr<double>(y);
            for (int x = 0; x < sz.width; ++x)
                if (ip[x]) absDev.push_back(std::abs(dp[x]));
        }
    }
    if (absDev.size() < 100)
        return report;
    std::nth_element(absDev.begin(), absDev.begin() + absDev.size() / 2, absDev.end());
    const double sigma = 1.4826 * absDev[absDev.size() / 2];
    if (sigma <= 0.)
        return report;

    const int minArea = std::max(10, qRound(30. * scale * scale));
    const int grow = std::max(2, qRound(5. * scale));
    cv::Mat growKernel = cv::getStructuringElement(cv::MORPH_ELLIPSE, cv::Size(2 * grow + 1, 2 * grow + 1));

    std::vector<cv::Mat> original(N);
    cv::Mat sum = cv::Mat::zeros(sz, CV_64F);
    for (int i = 0; i < N; ++i){
        original[i] = wfs[i]->data.clone();
        sum += original[i];
    }
    for (int i = 0; i < N; ++i){
        cv::Mat absDevI = cv::abs(dev[i]);
        cv::Mat bad = absDevI > 5. * sigma;
        cv::bitwise_and(bad, inner, bad);
        cv::Mat labels, stats, centroids;
        int n = cv::connectedComponentsWithStats(bad, labels, stats, centroids, 8, CV_32S);
        cv::Mat keep = cv::Mat::zeros(sz, CV_8U);
        int spots = 0;
        for (int l = 1; l < n; ++l){
            if (stats.at<int>(l, cv::CC_STAT_AREA) >= minArea){
                keep.setTo(255, labels == l);
                ++spots;
            }
        }
        if (spots == 0)
            continue;
        cv::dilate(keep, keep, growKernel);
        cv::bitwise_and(keep, M, keep);

        cv::Mat others = (sum - original[i]) / (N - 1);
        cv::Mat delta = original[i] - others;
        cv::Mat good;
        cv::bitwise_and(M, keep == 0, good);
        cv::Mat offset = maskedGaussian(delta, good, 15. * scale);
        cv::Mat w;
        keep.convertTo(w, CV_64F, 1. / 255.);
        cv::GaussianBlur(w, w, cv::Size(0, 0), 1.5 * scale);
        w *= 1.5;
        w = cv::min(w, 1.);
        w.setTo(0., M == 0);
        cv::Mat replaced = others + offset;
        cv::Mat one = cv::Mat::ones(sz, CV_64F);
        wfs[i]->data = original[i].mul(one - w) + replaced.mul(w);
        wfs[i]->workData = wfs[i]->data;
        wfs[i]->dirtyZerns = true;
        wfs[i]->wasSmoothed = false;
        report << QString("%1: %2 spot(s), %3 px").arg(i < names.size() ? names[i] : QString::number(i))
                  .arg(spots).arg(cv::countNonZero(keep));
    }
    return report;
}

void SurfaceManager::computeStandAstig(define_input *wizPage, QList<rotationDef *> list){
    // The old code demanded an exact 90 deg partner for every file and
    // compared doubles with ==, so an entry of 89.5 deg failed outright while
    // a perfectly usable set like 0/60/120 was rejected.  What decides whether
    // the stand cancels is the balance of the whole angle set for the order in
    // question: |sum exp(i*m*theta)| / N.  Zero is ideal, one means the set
    // says nothing about that order.  The fit below does not depend on the
    // cancellation any more, so a poor set is a warning, not an error.
    if (list.size() < 2){
        QMessageBox::warning(0, tr("Error"), tr("At least two rotations are needed."));
        wizPage->runpb->setText("compute");
        wizPage->runpb->setEnabled(true);
        return;
    }
    {
        const char *ordName[4] = {"", "coma", "astig", "trefoil"};
        QString poor;
        for (int m = 1; m <= 3; ++m){
            double cr = 0., cim = 0.;
            for (int i = 0; i < list.size(); ++i){
                double phi = m * wrapAngle(list[i]->angle) * M_PI / 180.;
                cr  += cos(phi);
                cim += sin(phi);
            }
            double bal = sqrt(cr * cr + cim * cim) / list.size();
            if (bal > 0.34)
                poor += QString("%1 (m=%2): %3   ").arg(QString(ordName[m])).arg(m).arg(bal, 0, 'f', 2);
        }
        // Abracadabra does not ask: the balance of every order is in the PDF anyway
        if (!poor.isEmpty() && m_askUnbalancedRotations){
            if (QMessageBox::Yes != QMessageBox::question(0, tr("Unbalanced rotations"),
                    tr("These orders are not balanced by the rotations you chose (0.00 would be ideal):\n\n%1\n\n"
                       "A 0/90 deg pair balances astigmatism only - stand coma and trefoil stay in the result.\n"
                       "Four rotations 90 deg apart balance all three.\n\n"
                       "The least squares fit still removes what it can. Continue?").arg(poor),
                    QMessageBox::Yes | QMessageBox::No)){
                wizPage->runpb->setText("compute");
                wizPage->runpb->setEnabled(true);
                return;
            }
        }
    }
    QApplication::setOverrideCursor(Qt::WaitCursor);
    spdlog::get("logger")->trace("computeStandAstig() create printer step 1");
    QPrinter printer(QPrinter::HighResolution);
    printer.setColorMode( QPrinter::Color );
    printer.setFullPage( true );
    printer.setOutputFileName( "stand.pdf" );
    printer.setOutputFormat( QPrinter::PdfFormat );

    int Width = getImageSize(printer);

    QTextEdit *editor = new QTextEdit;
    editor->resize(printer.pageLayout().paintRectPixels(printer.resolution()).size());

    QImage contour = QImage(Width ,Width, QImage::Format_ARGB32 );


    QwtPlotRenderer renderer;
    renderer.setDiscardFlag( QwtPlotRenderer::DiscardBackground );
    renderer.setDiscardFlag( QwtPlotRenderer::DiscardCanvasBackground );
    renderer.setDiscardFlag( QwtPlotRenderer::DiscardCanvasFrame );
    renderer.setDiscardFlag(QwtPlotRenderer::DiscardLegend);
    ContourPlot *plot =new ContourPlot(0,0,true);//m_contourPlot;
    plot->m_minimal = true;
    QList<int> unrotatedNdxs;

    QString html = ("<html><head/><body><h1><center>Test Stand Astig Removal</center></h1>"
                    "<h2><center>" + AstigReportTitle);
           html.append("    <font color='grey'>" + QLocale(QLocale::English).toString(QDate::currentDate(), "dd MMM yyyy") +
                       " " +QTime::currentTime().toString("HH:mm:ss")+"</font></center><h2>");
           html.append("<h3>Step 1. Counter rotate input files results:</h3>"
                       "Check that all the counter rotated images appear to be oriented the same way."
                       "If the stand astig is equal to or larger than the mirror astig they may not appear to be oriented the same way."
                       "But continue anyway and look for other features on the surface that rotated if possible."
            "<table border='1'style='ds margin-top:0px; margin-bottom:0px; margin-left:0px; margin-right:0px;'"
            " 'width='100%' cellspacing='2' cellpadding='0'>");
    html.append("<tr><td><p align='center'><b>Unrotated inputs</b></p></td>");
    html.append("<td><p align='center'><b> Counter Rotated </b></p></td></tr>");



    QTextDocument *doc = editor->document();
    QList<QString> doc1Res;
    doc->setPageSize(printer.pageLayout().paintRectPixels(printer.resolution()).size()); // This is necessary if you want to hide the page number
    QList<wavefront *> rotated;
    QList<wavefront *> inputs;
    editor->append("<tr>");
    // The wave fronts in the list before the wizard: they stay.  Kept as pointers, not as the
    // last row: loading the first input takes the Demo out of the list and every row after it
    // moves up one, so "rows after startingNdx" left the first input (N-0/0.wft) in the list.
    // The Demo is left out here: it is deleted, and a new wave front may get its address.
    QList<wavefront *> beforeWizard;
    for (int i = 0; i < m_wavefronts.size(); ++i)
        if (m_wavefronts[i]->m_origin != WavefrontOrigin::Demo)
            beforeWizard << m_wavefronts[i];

    // ---------------------------------------------------------------------
    // Pass 1.  Load every input first: the fit needs all rotations at once.
    // ---------------------------------------------------------------------
    QVector<int> inputNdx;
    for (int i = 0; i < list.size(); ++i){
        wizPage->m_log->append("Loading  " + list[i]->fname);
        QApplication::processEvents();
        loadWavefront(list[i]->fname);
        inputs.append(m_wavefronts[m_currentNdx]);
        inputNdx.append(m_currentNdx);
        unrotatedNdxs.append(m_currentNdx);
    }

    // ---------------------------------------------------------------------
    // Separate stand from mirror by least squares (see standfit.h).  Plain
    // averaging of counter rotated wavefronts only removes the stand when the
    // angle set happens to balance that azimuthal order; the fit removes it
    // for every separable order and, more useful, tells how far each rotation
    // is from the assumption that the stand repeats itself.
    // ---------------------------------------------------------------------
    wizPage->m_log->append("Fitting stand and mirror terms");
    QApplication::processEvents();
    std::vector<double> anglesDeg;
    std::vector<std::vector<double> > zerns;
    for (int i = 0; i < list.size(); ++i){
        anglesDeg.push_back(wrapAngle(list[i]->angle));
        zerns.push_back(inputs[i]->InputZerns);
    }
    StandFit sfit = fitStandZernikes(anglesDeg, zerns, Z_TERMS);

    // Remove the fitted stand from each input before counter rotating.
    QVector<int> correctedNdx;
    if (sfit.valid){
        QVector<int> zernsToUse;
        for (size_t k = 0; k < sfit.orders.size(); ++k){
            if (sfit.orders[k].separable)
                zernsToUse << sfit.orders[k].cosNdx << sfit.orders[k].sinNdx;
        }
        // Subtracting through subtract() would be wrong here: it marks the
        // result as already nulled (useSANull = false) because it assumes both
        // operands carry the mirror's null term and that it cancels.  The stand
        // map is a plain Zernike surface with no null in it, so the paraboloid
        // survived the subtraction and the "stand removed" wavefront came out
        // as 1.5 waves of bullseye.  Copy the input instead and take the map
        // off its data, so every flag - useSANull included - stays as it was.
        for (int i = 0; i < list.size(); ++i){
            const cv::Mat sm = standMapFromZernikes(*inputs[i], sfit.standZerns, zernsToUse);
            wavefront *corr = new wavefront(*inputs[i]);
            corr->data = inputs[i]->data - sm;
            corr->workData = corr->data;
            corr->name = QString("StandRemoved_%1").arg(list[i]->angle, 0, 'f', 1);
            corr->dirtyZerns = true;
            corr->wasSmoothed = false;
            m_wavefronts << corr;
            m_currentNdx = m_wavefronts.size() - 1;
            m_surfaceTools->addWaveFront(corr->name);
            correctedNdx.append(m_currentNdx);
            m_surface_finished = false;
            generateSurfacefromWavefront(m_currentNdx);
            while(!m_surface_finished){qApp->processEvents();}
        }
    }
    else {
        for (int i = 0; i < list.size(); ++i)
            correctedNdx.append(inputNdx[i]);
    }

    // ---------------------------------------------------------------------
    // Pass 2.  Counter rotate the stand corrected inputs and build page 1.
    // ---------------------------------------------------------------------
    for (int i = 0; i < list.size(); ++i){
        contour.fill( QColor( Qt::white ).rgb() );
        QPainter painter( &contour );

        wavefront * wf = inputs[i];
        plot->setSurface(wf);
        plot->resize(Width, .8 * Width);
        plot->replot();
        renderPlot( renderer, plot, &painter, QRectF(0,0,Width,.8 * Width) );

        QString imageName = QString("mydata://%1.png").arg(list[i]->fname);
        QString angle = QString("%1 Deg").arg(-list[i]->angle, 6, 'f', 2);
        doc->addResource(QTextDocument::ImageResource,  QUrl(imageName), QVariant(contour));
        doc1Res.append(imageName);
        html.append("<tr><td><p align='center'> <img src='" +imageName + "' /><br><b>" + angle + "</b></p></td>");

        // counter rotate the stand corrected copy

        wizPage->m_log->setText(QString("Counter Rotating ") + list[i]->fname.right(list[i]->fname.size() - list[i]->fname.lastIndexOf("/")-1));
        QApplication::processEvents();
        QList<int> l;
        l.append(correctedNdx[i]);
        int ndx = m_wavefronts.size();

        rotateThese(wrapAngle(list[i]->angle),l);
        rotated.append(m_wavefronts[ndx]);
        wf = m_wavefronts[ndx];

        loadComplete();
        plot->setSurface(wf);
        plot->resize(Width, .8 * Width);

        contour.fill( QColor( Qt::white ).rgb() );
        renderPlot( renderer, plot, &painter, QRectF(0,0,Width,.8 * Width) );
        angle = QString("%1 Deg").arg(-list[i]->angle, 6, 'f', 2);
        imageName = QString("mydata://CR%1%2.png").arg(list[i]->fname).arg(angle); // clazy:exclude=qstring-arg

        doc->addResource(QTextDocument::ImageResource,  QUrl(imageName), QVariant(contour));
        doc1Res.append(imageName);
        html.append("<td><p align='center'> <img src='" +imageName + "' /><br><b>Counter " + angle + "</b></p></td>");
        html.append("</tr>");
    }
    html.append("</table></body></html>");

    editor->setHtml(html);
    editor->setDocument(doc);

    //editor->show();
    wizPage->m_log->append("averaging rotated wave fronts");
    QApplication::processEvents();
    // Now average all the rotated ones.
    QList<wavefront *> wlist;
    QList<int> usedRotations;
    QString droppedRotations;
    for (int i = 0; i < rotated.size(); ++i){
        // A rotation whose residual stands out from the rest did not see the
        // same stand as the others.  It is NOT left out automatically any
        // more: on AR2615 leaving out 0 and 180 deg of a balanced 8 rotation
        // set made the result worse (their errors partly cancelled, the set
        // lost its balance, the noise floor fell only 5%).  The wizard says
        // which rotations to measure again (only far out ones, see
        // rotationDeviations()); the user decides.
        wlist << rotated[i];
        usedRotations << i;
    }
    if (wlist.size() < 2){
        wlist.clear();
        usedRotations.clear();
        droppedRotations.clear();
        for (int i = 0; i < rotated.size(); ++i){
            wlist << rotated[i];
            usedRotations << i;
        }
    }

    // Spots fixed to the camera (laser reflection, dust) out of each rotation.
    wizPage->m_log->append("removing spots fixed to the camera");
    QApplication::processEvents();
    QStringList rotNames;
    for (int i : usedRotations)
        rotNames << QString("%1 deg").arg(list[i]->angle, 0, 'f', 1);
    const QStringList spotReport = removeRotationOutliers(wlist, rotNames);
    for (const QString &s : spotReport)
        wizPage->m_log->append("  " + s);
    if (spotReport.isEmpty())
        wizPage->m_log->append("  none found");

    average(wlist);

    loadComplete();
    // now we have the average of all the counter rotated inputs.  That is the average with stand removed (hopefully.)
    m_standRemoved = m_wavefronts[m_currentNdx];
    // by row, not by name: the list may hold another "Average.wft" (the average of the last
    // direction in Abracadabra), and a rename by name relabelled that one instead
    m_surfaceTools->nameChangedN(m_currentNdx, QString("AverageStandRemoved"));
    m_standRemoved->name = QString("AverageStandRemoved");
    int avgNdx = m_currentNdx;  // the index of the average

    // How much of the average is measurement noise, from the same rotations
    // that went into it.
    wizPage->m_log->append("estimating the noise of the average");
    QApplication::processEvents();
    {
        QList<wavefront *> noiseInputs;
        std::vector<double> noiseAngles;
        for (int i : usedRotations){
            noiseInputs << inputs[i];
            noiseAngles.push_back(list[i]->angle);
        }
        QStringList dropped = droppedRotations.split(" ", Qt::SkipEmptyParts);
        computeRotationNoise(noiseInputs, noiseAngles, m_standRemoved, dropped.join(","));
        const RotationNoise &rn = m_standRemoved->rotationNoise;
        if (rn.valid){
            wizPage->m_log->append(QString("noise of one rotation %1 nm, noise floor of the average %2 nm")
                                   .arg(rn.sigmaNm, 0, 'f', 2).arg(rn.floorNm, 0, 'f', 2));
            double strehlNow = 0.;
            for (const RotationDeviation &d : rotationDeviations(rn, strehlNow)){
                if (d.ratio < 1.5 && !d.worth)
                    continue;
                wizPage->m_log->append(QString("Rotation %1: noise %2 nm = %3 x median; measured again it could "
                                               "lower the noise floor from %4 to %5 nm, Strehl %6 -> %7: %8")
                                       .arg(d.angle, 0, 'f', 1).arg(d.residualNm, 0, 'f', 2).arg(d.ratio, 0, 'f', 2)
                                       .arg(rn.floorNm, 0, 'f', 2).arg(d.floorIfTypicalNm, 0, 'f', 2)
                                       .arg(strehlNow, 0, 'f', 4).arg(d.strehlIfTypical, 0, 'f', 4)
                                       .arg(d.worth ? "worth measuring again" : "no need to measure again"));
            }
        }
    }

    QTextEdit *page2 = new QTextEdit;
    page2->resize(600,800);
    QTextDocument *doc2 = page2->document();
    QList<QString> doc2Res;
    html = ("<html><head/><body><h1>Test Stand Astig Removal</h1>"
            "<h3>Step 2. Averaged surface with stand induced terms removed:</h3>");
    ContourPlot *plotAvg =new ContourPlot(0,0,false);//m_contourPlot;

    plotAvg->setSurface(m_wavefronts[m_currentNdx]);
    contour = QImage(1.5 * Width,1.5 * Width, QImage::Format_ARGB32 );
    contour.fill( QColor( Qt::white ).rgb() );
    QPainter painter( &contour );
    plotAvg->resize(1.5 * Width, 1.5 * .8 * Width);
    // Same rect shape as the widget - it used to be rendered into a square,
    // which stretched the mirror by a quarter of its height.
    renderPlot( renderer, plotAvg, &painter, QRectF(0,0,1.5 * Width, 1.5 * .8 * Width) );

    QString imageName = "mydata://AvgAstigremoved.png";
    doc2->addResource(QTextDocument::ImageResource,  QUrl(imageName), QVariant(contour));
    doc2Res.append(imageName);
    html.append("<p> <img src='" +imageName + "' /></p>");
    html.append("</body></html>");
    page2->setDocument(doc2);
    page2->setHtml(html);
    //page2->show();


    /**************************************************************************************************/
    // PHASE 2
    // calculate stand astig for each input
    // for each input rotate the average by the input angle and subtract it from the input
    // plot the astig of each of the inputs which will be the stand only astig.

    wizPage->m_log->setText("computing stand astigs");
    QApplication::processEvents();
    QStringList phase2Lines;
    textres page3res = Phase2(list, inputs, avgNdx, Width, printer, &phase2Lines);

    // ---- record of this processing in the .wft footer ---------------------
    // "ARStand <key> <values>" lines, format in docs/wft-stand-info.md.  Read
    // by AR Figuring; DFTFringe itself only carries them along.  Set after
    // Phase2() because it rotates the average and rotating clears them.
    {
        auto num = [](double v){ return QString::number(v, 'f', 6); };
        QStringList info;
        info << "ARStand version 1";
        info << QString("ARStand program DFTFringe-AR %1").arg(QString(APP_VERSION));
        info << "ARStand date " + QDateTime::currentDateTime().toString("yyyy-MM-dd'T'HH:mm:ss");
        info << "ARStand units waves";
        QString angles = QString("ARStand rotations %1").arg(list.size());
        for (int i = 0; i < list.size(); ++i)
            angles += " " + num(list[i]->angle);
        info << angles;
        for (int i = 0; i < list.size(); ++i)
            info << QString("ARStand file %1 %2").arg(num(list[i]->angle)).arg(QDir::toNativeSeparators(list[i]->fname));
        for (int i = 0; i < list.size(); ++i){
            const std::vector<double> &z = inputs[i]->InputZerns;
            if (z.size() > 7)
                info << QString("ARStand input %1 %2 %3 %4 %5").arg(num(list[i]->angle))
                        .arg(num(z[4])).arg(num(z[5])).arg(num(z[6])).arg(num(z[7]));
        }
        info << phase2Lines;
        if (sfit.valid){
            info << QString("ARStand fit_sigma %1 %2").arg(sfit.n).arg(num(sfit.sigma));
            for (size_t k = 0; k < sfit.orders.size(); ++k){
                const StandFitOrder &o = sfit.orders[k];
                const char *nm = (o.cosNdx == 4) ? "astig" : (o.cosNdx == 6) ? "coma"
                               : (o.cosNdx == 9) ? "trefoil" : nullptr;
                if (!nm)
                    continue;
                const double se = (o.cosNdx < (int)sfit.mirrorSE.size()) ? sfit.mirrorSE[o.cosNdx] : 0.;
                info << QString("ARStand fit_%1 %2 %3 %4 %5 %6 %7 %8")
                        .arg(QString(nm)).arg(o.separable ? 1 : 0).arg(QString::number(o.balance, 'f', 3))
                        .arg(num(o.standX)).arg(num(o.standY))
                        .arg(num(o.mirrorX)).arg(num(o.mirrorY)).arg(num(se));
            }
            for (int i = 0; i < sfit.n && i < list.size() && i < (int)sfit.residual.size()
                            && i < (int)sfit.residualAstig.size(); ++i)
                info << QString("ARStand fit_residual %1 %2 %3").arg(num(list[i]->angle))
                        .arg(num(sfit.residual[i])).arg(num(sfit.residualAstig[i]));
        }
        else
            info << "ARStand fit_sigma 0 nan";
        const std::vector<double> &r = m_standRemoved->InputZerns;
        if (r.size() > 7)
            info << QString("ARStand result %1 %2 %3 %4")
                    .arg(num(r[4])).arg(num(r[5])).arg(num(r[6])).arg(num(r[7]));
        m_standRemoved->standInfo = info;
    }
    // ---- report of the least squares separation -------------------------
    QTextEdit *pageFit = new QTextEdit;
    pageFit->resize(600,800);
    QString fhtml = "<html><head/><body><h1>Test Stand Astig Removal</h1>"
                    "<h3>Step 0. Least squares separation of stand and mirror</h3>";
    if (!sfit.valid){
        fhtml.append("<p>Not enough usable rotations for the fit - the plain average was used.</p>");
    }
    else {
        fhtml.append(QString("<p>%1 rotations. Scatter of a single measurement about the model: "
                             "<b>%2 waves</b> rms.</p>").arg(sfit.n).arg(sfit.sigma, 0, 'f', 4));
        fhtml.append("<table border='1' cellspacing='2' cellpadding='2' width='90%'>"
                     "<tr><td><b>term</b></td><td><b>stand</b></td><td><b>mirror</b></td>"
                     "<td><b>+/-</b></td><td><b>balance</b></td></tr>");
        for (size_t k = 0; k < sfit.orders.size(); ++k){
            const StandFitOrder &o = sfit.orders[k];
            QString nm = QString(zernsNames[o.cosNdx]);
            if (nm.startsWith("X "))
                nm = nm.mid(2);
            if (!o.separable){
                fhtml.append(QString("<tr><td>%1</td><td colspan='4'>not separable with these "
                                     "rotations (balance %2)</td></tr>")
                             .arg(nm).arg(o.balance, 0, 'f', 2));
                continue;
            }
            double sm = sqrt(o.standX * o.standX + o.standY * o.standY);
            double mm = sqrt(o.mirrorX * o.mirrorX + o.mirrorY * o.mirrorY);
            fhtml.append(QString("<tr><td>%1</td><td>%2</td><td>%3</td><td>%4</td><td>%5</td></tr>")
                         .arg(nm).arg(sm, 0, 'f', 4).arg(mm, 0, 'f', 4)
                         .arg(sfit.mirrorSE[o.cosNdx], 0, 'f', 4).arg(o.balance, 0, 'f', 2));
        }
        fhtml.append("</table>");
        fhtml.append("<p>Magnitudes are in waves on the wavefront. <b>+/-</b> is the standard error of "
                     "the mirror term: a value that is not at least twice its own error has not been "
                     "measured, it has been guessed at. <b>balance</b> is how much of that order the "
                     "rotations leave undetermined - 0.00 is ideal, 1.00 means the set cannot tell "
                     "stand from mirror at all.</p>");

        fhtml.append("<h3>How well did the stand repeat itself?</h3>"
                     "<table border='1' cellspacing='2' cellpadding='2' width='70%'>"
                     "<tr><td><b>rotation</b></td><td><b>residual, waves</b></td>"
                     "<td><b>astig residual</b></td><td><b>used</b></td></tr>");
        // Advice to measure again only for a far out rotation, judged on the
        // noise residuals (rotationDeviations()); every rotation is used.
        double strehlNowDev = 0.;
        const std::vector<RotationDeviation> devs = rotationDeviations(m_standRemoved->rotationNoise, strehlNowDev);
        QString repeatThese;
        for (int i = 0; i < sfit.n && i < list.size(); ++i){
            const bool farOut = (int)devs.size() == sfit.n && devs[i].worth;
            QString verdict = farOut ? "<b>measure again</b>" : "yes";
            if (farOut)
                repeatThese += QString("%1 deg (%2 x the median) ")
                               .arg(list[i]->angle, 0, 'f', 1)
                               .arg(devs[i].ratio, 0, 'f', 1);
            fhtml.append(QString("<tr><td>%1</td><td>%2</td><td>%3</td><td>%4</td></tr>")
                         .arg(list[i]->angle, 0, 'f', 1)
                         .arg(sfit.residual[i], 0, 'f', 4)
                         .arg(sfit.residualAstig[i], 0, 'f', 4)
                         .arg(verdict));
        }
        fhtml.append("</table>");
        {
            QString dev = rotationDeviationTable(m_standRemoved->rotationNoise);
            if (!dev.isEmpty())
                fhtml.append(dev);
        }
        if (!repeatThese.isEmpty()){
            fhtml.append(QString("<p><b>Worth measuring again: %1</b><br>"
                                 "These rotations are far out from the rest: either the mirror sat "
                                 "differently on the supports that time, or the measurement itself was "
                                 "disturbed. Measure them again rather than leave them out - leaving "
                                 "one out breaks the balance of the angle set.</p>").arg(repeatThese));
        }
        else if (sfit.n >= 3){
            fhtml.append("<p>No rotation is far out from the others: none needs measuring again.</p>");
        }

        // ---- what this set of angles can and cannot do ----------------
        const StandFitOrder *oAst = 0, *oCom = 0, *oTre = 0, *oTet = 0;
        for (size_t k = 0; k < sfit.orders.size(); ++k){
            if (sfit.orders[k].cosNdx == 4)       oAst = &sfit.orders[k];
            else if (sfit.orders[k].cosNdx == 6)  oCom = &sfit.orders[k];
            else if (sfit.orders[k].cosNdx == 9)  oTre = &sfit.orders[k];
            else if (sfit.orders[k].cosNdx == 16) oTet = &sfit.orders[k];
        }
        fhtml.append("<h3>What these rotations can and cannot separate</h3><ul>");
        const char *nm4[4] = {"astigmatism", "coma", "trefoil", "tetrafoil"};
        const StandFitOrder *ord4[4] = {oAst, oCom, oTre, oTet};
        for (int j = 0; j < 4; ++j){
            if (ord4[j] == 0)
                continue;
            if (!ord4[j]->separable)
                fhtml.append(QString("<li><b>%1: cannot be separated at all</b> with these angles - "
                                     "the stand and the mirror look identical to this term.</li>")
                             .arg(QString(nm4[j])));
            else if (ord4[j]->balance > 0.34)
                fhtml.append(QString("<li>%1: only partly balanced (%2), so the stand part of it is "
                                     "removed less accurately.</li>")
                             .arg(QString(nm4[j])).arg(ord4[j]->balance, 0, 'f', 2));
            else
                fhtml.append(QString("<li>%1: balanced (%2).</li>")
                             .arg(QString(nm4[j])).arg(ord4[j]->balance, 0, 'f', 2));
        }
        fhtml.append("</ul>");
        if (sfit.n < 4){
            fhtml.append("<p><b>Four rotations 90 deg apart is the smallest set worth using.</b> "
                         "Two rotations have as many unknowns as measurements, so the residual is "
                         "zero whatever the stand did; three give a residual but 0/120/240 makes "
                         "trefoil inseparable. Four at 90 deg balance astigmatism, coma and trefoil "
                         "together and still leave something to check against.</p>");
        }
        // ---- analysis, conclusions, what to do next --------------------
        {
            std::vector<double> rs(sfit.residual);
            std::sort(rs.begin(), rs.end());
            const double medRes = rs.empty() ? 0.
                    : ((rs.size() % 2) ? rs[rs.size()/2]
                                       : 0.5 * (rs[rs.size()/2 - 1] + rs[rs.size()/2]));

            fhtml.append("<h3>What this measurement is worth</h3><ol>");

            if (oAst != 0 && oAst->separable){
                const double magAst   = sqrt(oAst->mirrorX * oAst->mirrorX + oAst->mirrorY * oAst->mirrorY);
                const double seAst    = sfit.mirrorSE[4];
                const double standAst = sqrt(oAst->standX * oAst->standX + oAst->standY * oAst->standY);

                if (magAst > 2.0 * seAst){
                    fhtml.append(QString("<li>Mirror astigmatism <b>%1 +/- %2 waves</b>. It is more "
                                         "than twice its own uncertainty, so it is a measurement and "
                                         "not a guess.</li>")
                                 .arg(magAst, 0, 'f', 4).arg(seAst, 0, 'f', 4));
                }
                else {
                    fhtml.append(QString("<li>Mirror astigmatism <b>%1 +/- %2 waves</b> - it does not "
                                         "reach twice its own uncertainty. <b>As far as this test can "
                                         "tell, the mirror astigmatism is not distinguishable from "
                                         "zero.</b> Do not chase it on the machine.</li>")
                                 .arg(magAst, 0, 'f', 4).arg(seAst, 0, 'f', 4));
                }

                if (standAst > 1.e-6 && magAst > 1.e-9){
                    fhtml.append(QString("<li>The stand puts in <b>%1 waves</b> of astigmatism, %2 "
                                         "times what is left for the mirror. While it is the larger "
                                         "of the two, the answer is set by how well the stand repeats "
                                         "itself - not by the interferometer.</li>")
                                 .arg(standAst, 0, 'f', 4).arg(standAst / magAst, 0, 'f', 1));
                }

                if (medRes > 1.e-9){
                    QString cmp = (medRes > 1.5 * magAst) ? "larger than"
                                : ((medRes > 0.67 * magAst) ? "about the same size as" : "smaller than");
                    fhtml.append(QString("<li>The part of the stand that did <b>not</b> repeat is %1 "
                                         "waves rms, %2 the mirror term itself.%3</li>")
                                 .arg(medRes, 0, 'f', 4).arg(cmp)
                                 .arg(medRes > magAst
                                      ? QString(" That is the whole difficulty: the support moves "
                                                "more between rotations than the figure being "
                                                "looked for.")
                                      : QString()));
                }
            }
            fhtml.append("</ol>");

            fhtml.append("<h3>How to make it better</h3><ul>");

            if (!repeatThese.isEmpty())
                fhtml.append(QString("<li><b>Measure again at %1</b> before anything else. One "
                                     "rotation out of step moves the answer outright, and it costs "
                                     "one measurement to put right.</li>").arg(repeatThese));

            if (oAst != 0 && oAst->separable){
                const double magAst = sqrt(oAst->mirrorX * oAst->mirrorX + oAst->mirrorY * oAst->mirrorY);
                const double seAst  = sfit.mirrorSE[4];
                if (magAst > 1.e-9 && seAst > 1.e-9){
                    const double ratio = 2.0 * seAst / magAst;      // how far from 2 sigma
                    const int nNeed = (int)ceil(sfit.n * ratio * ratio);
                    if (magAst > 2.0 * seAst){
                        fhtml.append(QString("<li>The astigmatism is already clear of its own noise. "
                                             "More rotations would only sharpen it: four times as many "
                                             "halve the error.</li>"));
                    }
                    else if (nNeed <= 24){
                        fhtml.append(QString("<li>To lift this astigmatism clear of its own noise you "
                                             "would need about <b>%1 rotations in total</b> instead of "
                                             "%2 - the error falls only as the square root of their "
                                             "number.</li>").arg(nNeed).arg(sfit.n));
                    }
                    else {
                        fhtml.append(QString("<li>Adding rotations will not settle this: it would take "
                                             "roughly <b>%1</b> of them to lift the astigmatism clear "
                                             "of its own noise. The scatter itself has to come down "
                                             "instead - a steadier support, calmer air, a longer "
                                             "settling time.</li>").arg(nNeed));
                    }
                }
            }

            fhtml.append("<li><b>Is it the air or is it the seating?</b> The residual above mixes the "
                         "two and cannot tell them apart on its own. Measure one angle twice without "
                         "touching the mirror - that difference is measurement noise. Then measure it "
                         "twice more, lifting the mirror and setting it back between them - that "
                         "difference is the seating. Feed them to this wizard as two entries at the "
                         "same angle; it takes repeated angles. If the scatter between rotations is "
                         "no worse than the untouched pair, the air is the limit and more rotations "
                         "help. If it matches the re-seated pair instead, the support is the limit "
                         "and more rotations will not help.</li>");

            fhtml.append("<li><b>What this test cannot see at all.</b> Anything that repeats exactly "
                         "at every rotation is invisible to it, however small the residual: terms with "
                         "no azimuthal variation (defocus, spherical), any order the angle set cannot "
                         "separate, errors of the interferometer itself, and - the one worth "
                         "remembering - a support that turns with the mirror. The whole method rests "
                         "on the stand being fixed in the room while the mirror turns in it. If the "
                         "same points of the glass sit on the same pads every time, that deformation "
                         "is locked to the mirror and is handed to it as figure.</li>");

            fhtml.append("<li><b>The check that is worth more than any of the above:</b> run the "
                         "series again on a different stand, or with a different number of supports. "
                         "If the mirror astigmatism survives that, it is in the glass. If it changes, "
                         "it was the support all along - repeatable, and therefore invisible to every "
                         "number on this page.</li>");

            fhtml.append("</ul>");
        }
        fhtml.append("<p>The residual is what is left of a rotation after the best common stand and "
                     "the mirror are taken out. It is the part of the stand that did NOT repeat, plus "
                     "measurement noise. Compare it with the mirror magnitudes above: if it is of the "
                     "same size, the stand moved as much as the thing you are trying to measure.</p>");
        if (sfit.n < 3){
            fhtml.append("<p><b>Two rotations cannot tell you anything about repeatability.</b> "
                         "The fit has as many unknowns as measurements, so the residual is zero by "
                         "construction. Use three or more rotations - four, 90 deg apart, is the "
                         "smallest set that also balances coma and trefoil.</p>");
        }
        if (!droppedRotations.isEmpty())
            fhtml.append(QString("<p>Rotations left out of the average: <b>%1</b></p>").arg(droppedRotations));
        fhtml.append("<p><b>What rotation can never remove:</b> terms with no azimuthal variation - "
                     "defocus and spherical aberration. A stand that bends the mirror symmetrically "
                     "looks exactly like figure and stays in the result no matter how many rotations "
                     "are averaged.</p>");
    }
    fhtml.append("<h3>Spots fixed to the camera</h3>");
    if (wlist.size() < 3)
        fhtml.append("<p>Not checked: at least three rotations are needed.</p>");
    else if (spotReport.isEmpty())
        fhtml.append("<p>None found.</p>");
    else {
        fhtml.append("<p>A spot that stays at one place of the camera (the reflection of the laser, dust on "
                     "the optics) lands on a different place of the mirror in every rotation. Where one "
                     "rotation stood out from the others like that, the average took the other rotations "
                     "there:</p><ul>");
        for (const QString &s : spotReport)
            fhtml.append("<li>" + s + "</li>");
        fhtml.append("</ul>");
    }
    fhtml.append("</body></html>");
    pageFit->setHtml(fhtml);

    QTabWidget *tabw = new QTabWidget();
    tabw->setTabShape(QTabWidget::Triangular);
    tabw->addTab(pageFit, "Stand fit");
    tabw->addTab(editor, "Page 1 input analysis");
    tabw->addTab(page2, "Page 2 Stand removed.");
    tabw->addTab(page3res.Edit, "Page 3 stand analysis");
    QScreen *screen = QGuiApplication::primaryScreen();
    QSizeF physicalSize = screen->availableSize();


    //tabw->resize(Width,2 * Width);
    tabw->setGeometry(Width, 200, 2 * Width, physicalSize.height()* .7);
    tabw->show();

    // build pdf doc from the three textedits
    QTextDocument pdfDoc;
    foreach( QString res, page3res.res){
        pdfDoc.addResource(QTextDocument::ImageResource, res, page3res.Edit->document()->resource(QTextDocument::ImageResource,res));
    }
    pdfDoc.addResource(QTextDocument::ImageResource, QString("mydata://StandContourZerns.png"),
                       page3res.Edit->document()->resource(QTextDocument::ImageResource,QString("mydata://StandContourZerns.png") ));
    pdfDoc.addResource(QTextDocument::ImageResource, QString("mydata://StandContourMat.png"),
                       page3res.Edit->document()->resource(QTextDocument::ImageResource,QString("mydata://StandContourMat.png") ));
    foreach(QString res, doc1Res){
        pdfDoc.addResource(QTextDocument::ImageResource, res, editor->document()->resource(QTextDocument::ImageResource,res));
    }
    foreach(QString res, doc2Res){
        pdfDoc.addResource(QTextDocument::ImageResource, res, page2->document()->resource(QTextDocument::ImageResource,res));
    }

     printer.setOutputFileName(AstigReportPdfName);
     QTextCursor cursor(&pdfDoc);
     QTextBlockFormat blockFormat;
     blockFormat.setPageBreakPolicy(QTextFormat::PageBreak_AlwaysBefore);
     // The PDF holds everything the wizard shows, its log included.
     cursor.insertHtml(pageFit->toHtml());
     cursor.insertBlock(blockFormat);
     cursor.insertHtml(editor->toHtml());
     cursor.insertBlock(blockFormat);
     cursor.insertHtml(page2->toHtml());
     cursor.insertBlock(blockFormat);
     cursor.insertHtml(page3res.Edit->toHtml());
     cursor.insertBlock(blockFormat);
     cursor.insertHtml("<h3>Wizard log</h3><pre>" + wizPage->m_log->toPlainText().toHtmlEscaped() + "</pre>");
     pdfDoc.print(&printer);
     if (!wizPage->showWork->isChecked()){
         //Delete all work wavefronts except the overall average with stand removed.
         QList<int> deleteThese;
         for (int i = m_wavefronts.size() -1; i >= 0; --i){
             if (m_wavefronts[i] != m_standRemoved && !beforeWizard.contains(m_wavefronts[i]))
                deleteThese.append(i);
         }
         deleteWaveFronts(deleteThese);
     }
     m_wavefronts << m_standAvg;
     m_surfaceTools->addWaveFront(m_standAvg->name);
     wizPage->runpb->setText("Compute");
     wizPage->runpb->setEnabled(true);

     m_surfaceTools->select(m_currentNdx);
     QApplication::restoreOverrideCursor();
}

void SurfaceManager::computeTestStandAstig(){
    if(m_standAstigWizard == nullptr){
        spdlog::get("logger")->trace("new standAstigWizard");
        m_standAstigWizard = new standAstigWizard(this);
        m_standAstigWizard->setAttribute( Qt::WA_DeleteOnClose, true );

        m_standAstigWizard->show();
    }
    else{
        // bring to front the already oppened window
        m_standAstigWizard->activateWindow();
        m_standAstigWizard->raise();
    }
}

void SurfaceManager::saveAllContours(){
    QSettings settings;
    QString lastPath = settings.value("lastPath","").toString();
    const QList<QByteArray> imageFormats = QImageWriter::supportedImageFormats();
    QStringList filter;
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

    QString fName = QFileDialog::getSaveFileName(0,
    tr("Save stats plot"), lastPath + "//allContours.jpg",filter.join( ";;" ));
    if (fName.isEmpty())
        return;

    m_allContours.save( fName );
}

#include "showallcontoursdlg.h" //TODO move
void SurfaceManager::showAllContours(){ //TODO move to contourview would make more sense as use only there
    showAllContoursDlg dlg; //TODO not closing on app close
    if (!dlg.exec()) {
        return;
    }
    QApplication::setOverrideCursor(Qt::WaitCursor);
    QList<int> list = surfaceAnalysisTools::get_Instance()->SelectedWaveFronts();
    QWidget *w = buildAllContours(list, dlg.getColumns()); //TODO parameter number of pixels unused here. update the dlg ui
    w->show();
    QApplication::restoreOverrideCursor();
}

// Draws the contour plots of the wave fronts in `list` (indexes into m_wavefronts, in this
// order) into m_allContours and returns the window that shows it (not shown yet).  Used by
// "Show Selected Wavefronts" and by Abracadabra.
QWidget *SurfaceManager::buildAllContours(const QList<int> &list, int cols){
    QRect rec = QGuiApplication::primaryScreen()->geometry();
    QApplication::setOverrideCursor(Qt::WaitCursor);
    ContourPlot *plot =new ContourPlot(0,0);//m_contourPlot; //TODO leaking ?
    //plot->m_minimal = true;
    if (cols < 1)
        cols = 1;
    int width = rec.width()/cols;
    int height = width * .82;

    int rows =  ceil((float)list.size()/cols);
    int columns = std::min((int)list.size(),int(ceil((float)list.size()/rows)));
    const QSizeF size(columns * (width + 10), rows * (height + 10));
    const QRect imageRect = QRect(0,0,size.width(),size.height());
    qDebug() << "save all" << imageRect;
    m_allContours = QImage( imageRect.size(), QImage::Format_ARGB32 );
    m_allContours.fill( QColor( Qt::white ).rgb() );
    QPainter painter( &m_allContours );
    QwtPlotRenderer renderer;
    if (plot->m_do_fill) {
        renderer.setDiscardFlag( QwtPlotRenderer::DiscardBackground );
        renderer.setDiscardFlag( QwtPlotRenderer::DiscardCanvasBackground );
    }
    renderer.setDiscardFlag( QwtPlotRenderer::DiscardCanvasFrame );
    renderer.setDiscardFlag(QwtPlotRenderer::DiscardLegend,false);
    renderer.setLayoutFlag( QwtPlotRenderer::FrameWithScales,false );
    for (int i = 0; i < list.size(); ++i)
    {
        wavefront * wf = m_wavefronts[list[i]];
        plot->setSurface(wf);

        //All these replots and updates are necessary to get the canvas updateAspectRatio to work properly.

        // Resize the outer plot so its internal canvas area will match
        // the requested image size.
        plot->resize(width, height);
        QCoreApplication::processEvents();
        // Now ensure the canvas is the target size
        if (plot->canvas())
            plot->canvas()->resize(width, height);
        plot->updateAspectRatio();
        plot->replot();
        plot->updateAspectRatio();
        plot->replot();


        int y_offset =  height * (i/columns) + 10;
        int x_offset = width * (i%columns) + 10;
        const QRectF topRect( x_offset, y_offset, width, height );
        renderer.render( plot, &painter, topRect );

    }
    painter.end();

    //image.save( "tmp.png" );
    QWidget *w = new QWidget;
    QVBoxLayout *layout = new QVBoxLayout;

    QScrollArea *scrollArea = new QScrollArea;

    QLabel *l = new QLabel();
    l->setPixmap(QPixmap::fromImage(m_allContours));
    l->setScaledContents( true );

    l->setSizePolicy( QSizePolicy::Ignored, QSizePolicy::Ignored );

    scrollArea->setWidget(l);
    scrollArea->setBackgroundRole(QPalette::Dark);
    scrollArea->setAutoFillBackground(true);
    QPushButton *savePb = new QPushButton("Save as Image",w);
    savePb->setMinimumSize(180, 40);
    savePb->setStyleSheet("font-size: 15px; padding: 4px 16px;");

    connect(savePb, &QAbstractButton::pressed, this, &SurfaceManager::saveAllContours);
    layout->addWidget(savePb,0,Qt::AlignHCenter);
    layout->addWidget(scrollArea);
    w->setLayout(layout);
    w->setWindowTitle("Contours of all WaveFronts.");

    height = 2 * rec.height()/3;
    width = rec.width();
    w->resize(width,height);
    QApplication::restoreOverrideCursor();
    return w;
}
void showImage(const QImage &img, const QString &title){
    QLabel *myLabel = new QLabel;
    myLabel->setPixmap(QPixmap::fromImage(img.scaled(1000,1000)));
    myLabel->setWindowTitle(title);
    myLabel->show();
}

#include "ui_reportdlg.h"
extern double g_lb, g_ub;   // histogram PV bounds (pixelstats.cpp)
void SurfaceManager::report(){


    if (m_wavefronts.size() == 0){
        QMessageBox::warning(0, tr(""),
                             tr("No wave front loaded to create a report for."));
        return;
    }


    // The actual PDF printer.
    QPrinter printer(QPrinter::QPrinter::HighResolution);


    //setup printer
    printer.setColorMode( QPrinter::Color );
    printer.setOutputFormat( QPrinter::PdfFormat );
    printer.setPageSize(QPageSize(QPageSize::A4));

    ReportDlg dlg(&printer);

    if (!dlg.exec())
        return;

    // Size report images off the PDF page itself, not the screen that happens to be
    // generating it - the old screen-width-based figure meant the same report came
    // out with differently sized images depending on which monitor/machine ran it.
    // A width of 1 is the text width: the page less the 2 cm margins that
    // QTextDocument::print() puts on each side.  It has to be in reportImageDpi()
    // pixels - a fixed 96 made a width-1 image the whole paper wide at 100% Windows
    // scaling (off the page) and smaller at 125%/150%.
    double pageWidthIn = printer.pageLayout().pageSize().size(QPageSize::Inch).width();
    double textWidthIn = pageWidthIn - 2 * 2 / 2.54;
    int finalWidth = qRound(textWidthIn * reportImageDpi());
    // Tallest an image may be: the text height less room for a caption or table
    // header on the same page.
    double pageHeightIn = printer.pageLayout().pageSize().size(QPageSize::Inch).height();
    int maxImageHeight = qRound(0.9 * (pageHeightIn - 2 * 2 / 2.54) * reportImageDpi());

    printer.setFullPage( true );

    printer.setOutputFileName( dlg.fileName );
    int width = printer.width();
    int height = printer.height();

    QRect printer_rect = printer.pageLayout().paintRectPixels(printer.resolution());
    qDebug() << "printer rect" << printer_rect << printer.resolution() << width << height;
    QPainter PDFPainter;//(&printer);  //Paints stuff to pdf printer
    QTextEdit *editor = new QTextEdit;
    //editor->resize(width/2,height/2);


    mirrorDlg *md = mirrorDlg::get_Instance();
    wavefront *wf = m_wavefronts[m_currentNdx];

    metricsDisplay *metrics = metricsDisplay::get_instance();
    QString title("<html><body><table width = '100%'><tr><td></td><td><h1><center>Interferometry Report for " +
                  dlg.title + "</center></td><td>"
                  + QLocale(QLocale::English).toString(QDate::currentDate(), "dd MMM yyyy") +
                  " " +QTime::currentTime().toString("HH:mm:ss")+"<br>DFTFringe Version:"+APP_VERSION+"</td></tr></table>");

    QString Diameter = (md->isEllipse()) ? " Horizontal Axis: " : " Diameter: " +QString().number(md->diameter,'f',1) ;
    QString ROC = (md->isEllipse()) ? "Vertical Axis: " + QString().number(md->m_verticalAxis) : "ROC: " +  QString().number(md->roc,'f',1);
    QString FNumber = (md->isEllipse()) ? "" : "Fnumber: " + QString().number(md->FNumber,'f',1);
    QString BFC = (md->isEllipse()) ? " Flat" : "Best Fit CC: " +metrics->mCC->text();
    // PV as a simple fraction 1/N (N a round number), from the histogram bounds;
    // falls back to the full wavefront range if the histogram was never set up.
    double pvVal = g_ub - g_lb;
    if (!(pvVal > 0))
        pvVal = wf->max - wf->min;
    QString pvText = "n/a";
    if (pvVal > 0){
        double n = 1. / pvVal;
        int nr = qMax(1, qRound(n));
        pvText = QString("1/%1 wave (%2)").arg(nr).arg(pvVal, 0, 'f', 3);
    }
    QString html = "<p style=\'font-size: 2em'>"
            "<table border='1' width = '100%'><tr><td>" + Diameter + " mm</td><td>" + ROC + " mm</td>"
            "<td>" +FNumber+ "</td></tr>"
            "<tr><td> RMS: " + QString().number(wf->std,'f',3) +
                QString(" waves at %1 nm").arg(outputLambda, 6, 'f', 1) + "<br>PV: " + pvText + "</td><td>Strehl: " + metrics->mStrehl->text() + "%STREHL_RANGE%" +
            "</td><td>" + BFC + "</td></tr>"
            "<tr><td>" + ((md->isEllipse()) ? "":"Desired Conic: " + QString::number(md->cc)) + "</td><td>" +
            ((md->doNull) ? QString("SANull: %1").arg(md->z8 * md->cc, 6, 'f', 4) : "No software Null") + "</td>"
            "<td>Waves per fringe: " + QString::number(md->fringeSpacing) + "<br>Interferogram Wave length: "+ QString::number(md->lambda) + "nm</td></tr>"
            "</table></p>";

    // How far the RMS and Strehl above can be trusted: the noise left in a
    // rotation average, worked out when the average was made.
    QString accuracy = "<p><br><table border='1' width='100%'><tr><th colspan='2'><h2>Accuracy / reliability</h2></th></tr>";
    const RotationNoise &rn = wf->rotationNoise;
    QString strehlRange;
    // With no noise estimate (no rotation average of 4 or more) the section
    // is left out altogether - see accuracy.clear() below.
    if (rn.valid){
        auto strehl = [](double rmsWaves){ return exp(-pow(2. * M_PI * rmsWaves, 2)); };
        double rmsNm = wf->std * outputLambda;
        auto nmText = [](double nm){
            return QString("%1 nm (%2 waves at %3 nm)").arg(nm, 0, 'f', 2)
                    .arg(nm / outputLambda, 0, 'f', 4).arg(outputLambda, 0, 'f', 1);
        };

        // Smoothing takes part of the noise with it, so the figures are taken
        // for the smoothing in use: Zernike smoothing of this wavefront, else
        // the Gaussian blur setting.
        double sigmaNm = rn.sigmaNm;
        double refRmsNm = rn.rmsNm;
        QString smoothing = "none";
        bool haveEntry = true;
        const int gb = m_GB_enabled ? m_gbValue : 0;
        if (rn.smoothOrder > 0){
            smoothing = QString("Zernike smoothing to order %1").arg(rn.smoothOrder);
            haveEntry = false;
            for (size_t i = 0; i < rn.zernOrder.size() && i < rn.zernSigmaNm.size() && i < rn.zernRmsNm.size(); ++i)
                if (rn.zernOrder[i] == rn.smoothOrder){
                    sigmaNm = rn.zernSigmaNm[i];
                    refRmsNm = rn.zernRmsNm[i];
                    haveEntry = true;
                }
            if (gb > 0)
                smoothing += QString(" and Gaussian blur %1%").arg(gb);
        }
        else if (gb > 0){
            smoothing = QString("Gaussian blur %1%").arg(gb);
            haveEntry = false;
            for (size_t i = 0; i < rn.blurPct.size() && i < rn.blurSigmaNm.size() && i < rn.blurRmsNm.size(); ++i)
                if (qRound(rn.blurPct[i]) == gb){
                    sigmaNm = rn.blurSigmaNm[i];
                    refRmsNm = rn.blurRmsNm[i];
                    haveEntry = true;
                }
        }
        double floorNm = sigmaNm / sqrt((double)rn.n);
        // The surface with the noise removed is always taken from the
        // unsmoothed figures: smoothing removes real fine detail of the glass
        // as well as noise, and taking the noise off a smoothed RMS on top of
        // that credited the smoothing twice.
        const double baseRmsNm = rn.rmsNm;
        const double baseFloorNm = rn.floorNm;
        double cleanSq = baseRmsNm * baseRmsNm - baseFloorNm * baseFloorNm;

        bool stale = !haveEntry || (rn.smoothOrder > 0 && gb > 0)
                || rn.removed != metricRemovedTerms(m_surfaceTools)
                || fabs(rmsNm - refRmsNm) > qMax(0.02 * refRmsNm, 0.05);
        if (!haveEntry || (rn.smoothOrder > 0 && gb > 0))
            accuracy += QString("<tr><td colspan='2'><font color='red'>The noise was not worked out for this "
                                "smoothing (%1); the figures below are for the unsmoothed surface.</font></td></tr>")
                    .arg(smoothing);
        else if (stale)
            accuracy += QString("<tr><td colspan='2'><font color='red'>The wavefront or the RMS settings changed "
                                "since this estimate was made (RMS then %1 nm, terms removed then: %2). "
                                "The figures below may not apply.</font></td></tr>")
                    .arg(refRmsNm, 0, 'f', 2).arg(rn.removed.isEmpty() ? QString("none") : rn.removed);

        QString rotations = QString::number(rn.n);
        if (!rn.dropped.isEmpty())
            rotations += QString(" (left out of the average by the stand fit: %1 deg)").arg(rn.dropped);
        accuracy += "<tr><td>Rotations in the average</td><td>" + rotations + "</td></tr>";
        accuracy += "<tr><td>Smoothing</td><td>" + smoothing + "</td></tr>";
        accuracy += "<tr><td>Noise of one rotation (sigma)</td><td>" + nmText(sigmaNm) + "</td></tr>";
        accuracy += "<tr><td>Noise floor of the average (sigma / sqrt(N))</td><td>" + nmText(floorNm) + "</td></tr>";
        accuracy += "<tr><td>Measured RMS / Strehl</td><td>" + nmText(rmsNm) +
                QString(" / %1").arg(strehl(wf->std), 0, 'f', 4) + "</td></tr>";
        if (cleanSq > 0){
            double cleanNm = sqrt(cleanSq);
            // The floor itself is an estimate from N rotations with N-2 degrees
            // of freedom; sigma is known to about 1/sqrt(2*dof) of itself.
            // The range is the Strehl for the floor that much lower and higher.
            const double rel = 1. / sqrt(2. * qMax(1, rn.n - 2));
            const double floorLo = baseFloorNm * qMax(0., 1. - rel);
            const double floorHi = baseFloorNm * (1. + rel);
            const double strehlLo = strehl(sqrt(baseRmsNm * baseRmsNm - floorLo * floorLo) / outputLambda);
            const double strehlHi = strehl(sqrt(qMax(0., baseRmsNm * baseRmsNm - floorHi * floorHi)) / outputLambda);
            accuracy += "<tr><td>RMS / Strehl with the noise removed (no smoothing)</td><td>" + nmText(cleanNm) +
                    QString(" / %1 (range %2 - %3)<br>from %4 nm RMS and %5 nm noise floor without smoothing")
                    .arg(strehl(cleanNm / outputLambda), 0, 'f', 4)
                    .arg(strehlLo, 0, 'f', 4).arg(strehlHi, 0, 'f', 4)
                    .arg(baseRmsNm, 0, 'f', 2).arg(baseFloorNm, 0, 'f', 2) + "</td></tr>";
            // Under the measured Strehl in the header, which stays as DFTFringe
            // gives it - but only when the estimate applies to this wavefront.
            // mStrehl's text leaves its big <FONT> open, hence the </font>.
            if (!stale)
                strehlRange = QString("</font><br><font size='3'>(with noise removed: %1 - %2)</font>")
                        .arg(strehlLo, 0, 'f', 3).arg(strehlHi, 0, 'f', 3);
        }
        else {
            accuracy += "<tr><td>RMS / Strehl with the noise removed (no smoothing)</td><td>The measured RMS is within the noise "
                        "floor: the surface error cannot be told apart from the noise.</td></tr>";
        }
        QStringList deviating;
        for (size_t i = 0; i < rn.angles.size() && i < rn.residualNm.size() && i < rn.deviating.size(); ++i)
            if (rn.deviating[i])
                deviating << QString("%1 deg (%2 nm)").arg(rn.angles[i], 0, 'f', 1).arg(rn.residualNm[i], 0, 'f', 2);
        accuracy += "<tr><td>Deviating rotations (residual &gt; 1.5 x median)</td><td>" +
                (deviating.isEmpty() ? QString("none") : deviating.join(", ")) + "</td></tr>";
        // What the range does and does not stand for.  Nothing is assumed:
        // errors no measurement here can see are named, not given a number.
        accuracy += QString("<tr><td>Included in the range</td><td>The noise of the separate measurements, "
                            "the mirror sitting differently on its support each time included, and how "
                            "well that noise is known from %1 rotations (+/- %2%). Test errors fixed in the "
                            "lab that are not rotationally symmetric are removed with the stand.</td></tr>")
                .arg(rn.n).arg(100. / sqrt(2. * qMax(1, rn.n - 2)), 0, 'f', 0);
        accuracy += "<tr><td>Not included</td><td><i>Rotationally symmetric test errors (of the Bath "
                    "interferometer itself, and null error from RoC/diameter). Detail finer than the "
                    "resolution of the interferogram processing (fine zones, micro roughness) is not "
                    "in the RMS at all.</i></td></tr>";
    }
    accuracy += "</table></p>";
    if (!rn.valid)
        accuracy.clear();
    html.replace("%STREHL_RANGE%", strehlRange);

    // How to read the section above, at the end of the report - only when the
    // section has figures to read.  Entities, not UTF-8, for the math signs.
    QString accuracyGuide;
    if (rn.valid){
        auto row = [](const QString &term, const QString &text){
            return "<tr><td width='28%'><b>" + term + "</b></td><td>" + text + "</td></tr>";
        };
        accuracyGuide =
            "<p style=\"page-break-before:always\"><br></p>"
            "<h2>How to read the \"Accuracy / reliability\" section</h2>"
            "<p>Every interferometric measurement contains some noise besides the shape of the mirror: "
            "air turbulence, vibration, the mirror sitting slightly differently on its support. "
            "Noise always adds to the measured RMS, so the mirror itself is slightly better.</p>"
            "<table border='1' width='100%' cellspacing='0' cellpadding='6'>"
            + row("Rotations in the average",
                  "The mirror is measured in several positions, rotated relative to the test stand. "
                  "Errors of the test setup stay fixed while the mirror turns, so they are separated and "
                  "removed (the standard rotation test). What is left is the noise of each measurement.")
            + row("Smoothing",
                  "The map shown may be lightly smoothed. The measured RMS and the noise next to it are for "
                  "the map as shown. The noise removal is always done without smoothing, so the smoothing is "
                  "not counted twice.")
            + row("Noise of one rotation /<br>Noise floor of the average",
                  "The noise of a single measurement, and the noise left in the average of N measurements, "
                  "which is smaller by &#8730;N (the standard rule for averaging).")
            + row("Measured RMS / Strehl",
                  "The result as measured, with the noise still in it.")
            + row("RMS / Strehl with the noise removed",
                  "Noise and mirror error add in quadrature (the standard rule for independent errors), so "
                  "the noise can be taken out:"
                  "<p align='center'><i>RMS<sub>mirror</sub> = &#8730;(RMS<sub>measured</sub><sup>2</sup> "
                  "&#8722; noise<sup>2</sup>)</i></p>"
                  "The range shows how well the noise is known from the number of measurements, "
                  "<i>1 / &#8730;(2&#183;(N &#8722; 2))</i> (standard statistical formula). When the range "
                  "reaches a Strehl of 1.000, the remaining errors of the mirror are at the resolution limit "
                  "of the test.")
            + row("Deviating rotations",
                  "Measurements noisier than 1.5&#215; the median, usually because the mirror sat slightly "
                  "differently on its support. They are only marked and stay in the average, so nothing is "
                  "discarded to improve the result.")
            + row("Units",
                  "All figures are wavefront error at the stated wavelength. The surface error is half of that.")
            + "</table>";
    }

    // zerenike values
    QString zerns("<p>This is a flat so no zernike values are computed.</p>");
    if (!md->isEllipse()){
        zerns = "<p><br><table width='100%' border = '1'>"
                "<tr><th colspan = '2'><h2>" +
                ((!md->m_useAnnular) ? QString("Zernike Values at interferogram wavelength") :
                 QString("Annular Zernike Values %1\% center hole").arg(100 * md->m_annularObsPercent, 6,'f',2))+
                "</h2></th></tr>"
                "<tr><td><table  border='1' width='40%'>";
        zerns.append("<tr><th>Term</th><td><table width = '100%'><tr><th>Wyant</th><th>RMS</th></tr></table></td></tr>");
        int half = Z_TERMS/2 +2;
        for (int i = 3; i < half; ++i){
            double val = wf->InputZerns[i];
            bool enabled = true;
            if (static_cast<size_t>(i) < wf->zernEnablesApplied.size()) {
                enabled = wf->zernEnablesApplied[i];
            }
            if ( i == 3 && m_surfaceTools->m_useDefocus){
                val = m_surfaceTools->m_defocus;
                enabled = true;
            }
            if ( i == 8 && md->doNull){
                val -= md->z8 * md->cc;
            }


            zerns.append("<tr><td>" + QString(zernsNames[i]) + "</td><td><table width = '100%'><tr><td>" + QString("%1 </td><td>%2</td></tr></table>").arg(
                             val, 6, 'f', 3).arg(computeRMS(i,val), 6, 'f', 3) + "</td><td>" +
                         QString((enabled) ? QString("") : QString("Disabled")) + "</td></tr>");
            if (i == 5){
                double x = wf->InputZerns[4];
                double y = wf->InputZerns[5];
                double mag = sqrt(x * x + y * y);
                double angle = atan2(y,x)/2;

                zerns.append("<tr><td>astig Polar</td><td><table width = '100%'><tr><td>"
                             + QString("%1 </td><td>%2 Deg.</td></tr></table>").arg(
                                 mag, 6, 'f', 3).arg(angle * (180.0 / M_PI), 6, 'f', 3) + "</td><td>" +
                             QString((enabled) ? QString("") : QString("Disabled")) + "</td></tr>");
            }
        }


        zerns.append("</table></td>");

        zerns.append("<td><table border='1' width = '50%'>"
                     "<tr><th>Term</th><td><table width = '100%'><tr><th>Wyant</th><th>RMS</th></tr></table></tr>");

        for (int i = half; i < Z_TERMS; ++i){
            double val = wf->InputZerns[i];
            bool enabled = true;
            if (static_cast<size_t>(i) < wf->zernEnablesApplied.size()) {
                enabled = wf->zernEnablesApplied[i];
            }
            zerns.append("<tr><td>" + QString(zernsNames[i]) + "</td><td><table width = '100%'><tr><td>" + QString("%1</td><td>%2</td></tr></table>").arg(
                                                                                                                             val, 6, 'f', 3).arg(computeRMS(i,val), 6, 'f', 3) + "</td><td>" +
                         QString((enabled) ? QString("") : QString("Disabled")) + "</td></tr>");
        }
        zerns.append("</table></td></tr></table></p>");

    }
    QString tail = "</body></html>";
    QTextDocument *doc = editor->document();

    oglRendered oglw;



//    QLabel *myLabel2 = new QLabel;
//    myLabel2->setPixmap(QPixmap::fromImage(surfaceandLegend.scaled(finalWidth,finalWidth,
//                                                                   Qt::KeepAspectRatio,
//                                                               Qt::SmoothTransformation)));
//    myLabel2->setWindowTitle("3d Surface and legend");
//    myLabel2->show();
    // add surface 3D graph
    QString imagesHtml;
    // The first image follows the Zernike table directly and needs more room above
    // it than the gap between two images, or it looks stuck to the table.  Qt 5
    // drops the top margin of a block that follows a table (margin-top:30px gave
    // only ~6pt in the PDF), so the room comes from an empty line of large text,
    // which every Qt version lays out at its full height.
    auto imagePara = [&imagesHtml](const QString &src){
        QString spacer = imagesHtml.isEmpty()
            ? QString("<p style='margin-top:0px; margin-bottom:0px; font-size:20pt'>&nbsp;</p>")
            : QString();
        return spacer + QString("<p style='margin-top:12px'><img src='%1'></p>").arg(src);
    };

    // Every image goes in a paragraph of its own.  A bare <img> after a
   // "<p><br>&nbsp;</p>" spacer was laid out on one page but printed at the top
   // of the next, leaving an image-sized blank gap after every picture.
   //get the profile plot image
   if (dlg.ui->showProfile->isChecked()){
       QImage profile = QImage(m_profilePlot->size(),QImage::Format_ARGB32);
       QPainter p2(&profile);
       ((MainWindow*)(parent()))->m_profilePlot->render(&p2);

         QString review("mydata://review.png");
         doc->addResource(QTextDocument::ImageResource,  QUrl(review),
              QVariant(fitReportImage(profile, dlg.profileWidth * finalWidth, maxImageHeight)));
             imagesHtml.append(imagePara(review));
   }

   // get the contour plot image
   if (dlg.ui->showContour->isChecked()){
       QSize stmp = m_contourView->size();
       QImage contourImg(stmp, QImage::Format_ARGB32);
       QPainter contourPainter(&contourImg);
       m_contourView->repaint();
       m_contourView->render(&contourPainter);

       QString contour("mydata://contour.png");
       doc->addResource(QTextDocument::ImageResource,  QUrl(contour),
            QVariant(fitReportImage(contourImg, dlg.contourWidth * finalWidth, maxImageHeight)));
       imagesHtml.append(imagePara(contour));
   }

    // 3D Surface
    if (dlg.ui->show3D->isChecked()){
        // assemble the surface metrics from the OG 3D view and the color map legend
        // put into the OGLW window that will provide the titles and placement.
        QImage SurfaceImage =m_SurfaceGraph->render(1000, 1000);
        // Draw the legend again at the height of this render of the model. The
        // legend of the live view is sized from the on-screen 3D window, not from
        // this image, and came out almost twice as tall as the model; the composite then got as tall as the legend and the
        // model shrank to a part of it in the PDF.  (Rendering the QLabel instead clipped it to the
        // label's on-screen width and cut the scale numbers.)
        const int modelHeight = qRound(SurfaceImage.height() / SurfaceImage.devicePixelRatio());
        QImage legend = m_SurfaceGraph->legendPixmap(modelHeight).toImage()
                            .convertToFormat(QImage::Format_ARGB32);

        // Don't scale the legend pixmap down to the "legend" label's width here -
        // at this point oglw hasn't been shown yet, so that width is whatever
        // Designer left it at (a couple of pixels for the "L" placeholder text),
        // which squashed the scale numbers down to nothing. Let it flow through
        // at its natural (already correctly sized) resolution instead.
        oglw.getLegend()->setPixmap(QPixmap::fromImage(legend));
        oglw.getModel()->setPixmap(QPixmap::fromImage(SurfaceImage));
        // Keep the model label at the full render size. Otherwise show() clamps the
        // never-resized window to 2/3 of the screen (less with Windows display
        // scaling), the label shrinks and only the top of the 3D view is kept.
        oglw.getModel()->setFixedSize(SurfaceImage.size() / SurfaceImage.devicePixelRatio());
        oglw.setAttribute(Qt::WA_DontShowOnScreen);
        oglw.layout()->activate();
        oglw.resize(oglw.sizeHint());
        oglw.show();    // show on stack to get metrics.

        // Grab the whole window (title row + model + caption + legend) rather than
        // model width + caption/legend width by model height: that left out the
        // title row, so the bottom of the model was cut, and any part of the
        // (uninitialized) image the window didn't cover showed as garbage pixels
        // right of the legend. Fill it first so nothing undefined can show through.
        QImage surfaceandLegend(oglw.size(), QImage::Format_ARGB32);
        surfaceandLegend.fill(Qt::white);
        QPainter painterSurfaceandLegend(&surfaceandLegend);
        oglw.render(&painterSurfaceandLegend);
        painterSurfaceandLegend.end();
        QString surfPath("mydata://surface.png");
        doc->addResource(QTextDocument::ImageResource,  QUrl(surfPath),
                         QVariant(fitReportImage(surfaceandLegend, dlg.surfaceWidth * finalWidth, maxImageHeight)));
        imagesHtml.append(imagePara(surfPath));
    }
    // star test
    if (dlg.ui->showStarTest->isChecked()){

        // add star test if not testing a
        if (!md->isEllipse()){
            SimulationsView *sv = SimulationsView::getInstance(0);
            // Render at the same modest inflation the Ronchi/Foucault capture below uses.
            // Blowing this up to the printer's pixel width (as before) left the star test
            // captions and the PSF/MTF plot text at a fixed point size on a much bigger canvas,
            // so they came out a tiny fraction of their normal size once scaled back down.
            sv->resize(finalWidth * 2., finalWidth * 2.);
            sv->on_MakePB_clicked();
            QImage svImage = QImage(sv->size(),QImage::Format_ARGB32 );

            QPainter p3(&svImage);
            sv->render(&p3);
            QString svpng("mydata://sv.png");
            doc->addResource(QTextDocument::ImageResource,  QUrl(svpng),
                  QVariant(fitReportImage(svImage, dlg.startestWidth * finalWidth, maxImageHeight)));
                imagesHtml.append(imagePara(svpng));
                imagesHtml.append("<h2>Star test simulation (defocused, in and out of focus) and PSF/MTF plots from analysis data.</h2>");
        }
    }
    // Ronchi and Foucault
    if (dlg.ui->showRonchi->isChecked())
    {
        int currentTab = ((MainWindow*)(parent()))->getCurrentTab();
        ((MainWindow*)(parent()))->setTab(4);
        foucaultView *fv = foucaultView::get_Instance(0);
        fv->resize(finalWidth * 2., finalWidth * 2. );
        qApp->processEvents();

        QImage *fvImage = fv->render();

        QString fvpng("mydata://fv.png");
        doc->addResource(QTextDocument::ImageResource,  QUrl(fvpng),
                         QVariant(fitReportImage(*fvImage, dlg.ronchiWidth * finalWidth, maxImageHeight)));

        // Keep the image on the same page as its own caption instead of letting it
        // fall wherever the previous section's flow happens to end.
        imagesHtml.append("<p style=\"page-break-before:always\"><br><img src='" + fvpng + "'></p>");
        QString ronchiCaption("Ronchi and Foucault images simulated from analysis data.");
        if (fv->isAutocollimating())
            ronchiCaption += " Simulated at autocollimation (double pass), with the mirror's null removed.";
        imagesHtml.append("<h2>" + ronchiCaption + "</h2>");
        delete fvImage;
        ((MainWindow*)(parent()))->setTab(currentTab);
    }

    // add igram
    QImage igram = ((MainWindow*)(parent()))->m_igramArea->igramDisplay;
    if (dlg.ui->showIgram->isChecked() && igram.width() > 0){

        QString sigram("mydata://igram.png");
        doc->addResource(QTextDocument::ImageResource,  QUrl(sigram),
                         QVariant(fitReportImage(igram, dlg.igramWidth * finalWidth, maxImageHeight)));
        imagesHtml.append("<table  style=\"page-break-before:always\" border = \"1\"><tr><th>typical interferogram</th></tr> <tr><td> <img src='" +
                           sigram + "'></td></tr></table><br>");
    }
    if (dlg.ui->showHistogram->isChecked()){
        // add pixel stats window (composed from data, the live widget is left alone)
        QImage pixStats = m_contourView->getPixstatsImage();
        QString pixStat("mydata://pixStat.png");
        doc->addResource(QTextDocument::ImageResource, QUrl(pixStat),
                         // At full width it is taller than the text height and fills the last page.
                         QVariant(fitReportImage(pixStats, 0.7 * dlg.histoWidth * finalWidth, maxImageHeight)));
        imagesHtml.append("<table  style=\"page-break-before:always\" border = \"1\"><tr><th>Pixel Histogram and Slope error</th></tr> <tr><td> <img src = '" +
                           pixStat + "'></td></tr></table>");
    }
    editor->setHtml(title + html + accuracy + zerns + imagesHtml + accuracyGuide + tail);
    editor->print(&printer);
    if (dlg.ui->showPDF->isChecked()){
        QDesktopServices::openUrl(QUrl::fromLocalFile(dlg.fileName));
     }

    delete editor;

}
#include "unwraperrorsview.h"
void SurfaceManager::showUnwrap(){
    if (m_wavefronts.size() >0){
        unwrapErrorsView dlg(*m_wavefronts[m_currentNdx]);
        dlg.exec();
    }
}
void SurfaceManager::initWaveFrontLoad(){
    diamResp = ASK;
    rocResp = ASK;
    lambdResp = ASK;
    annulResp = ASK;
    edgeResp = ASK;
}
void SurfaceManager::transform(){
    if (m_wavefronts.length() == 0){
        QMessageBox::warning(0,"Warning","No wave fronts loaded.");
        return;
    }
    TransformWaveFrontDlg dlg;
    connect(&dlg, &TransformWaveFrontDlg::flipLR, this, QOverload<>::of(&SurfaceManager::flipHorizontal));
    connect(&dlg, &TransformWaveFrontDlg::flipV, this,  QOverload<>::of(&SurfaceManager::flipVertical));
    connect(&dlg, &TransformWaveFrontDlg::resizeW, this, &SurfaceManager::resizeW);
    connect(&dlg, &TransformWaveFrontDlg::changeWavelength, this, QOverload<double>::of(&SurfaceManager::changeWavelength));

    dlg.exec();
}

void SurfaceManager::memoryLow(){
    int resp = QMessageBox::warning(0,"low on memory", "Do you want to continue?");
        okToContinue = resp;
}
void SurfaceManager::resize( wavefront *wf, int size){
    wavefront *nwf = new wavefront();
    *nwf = *wf;
    nwf->dirtyZerns = true;
    cv::Mat newData;
    cv::Mat newMask;
    cv::resize(wf->data,newData, cv::Size(size,size));
    cv::resize(wf->mask, newMask, cv::Size(size,size));
    nwf->data = newData.clone();
    nwf->mask = newMask.clone();

    nwf->m_outside.m_center.rx() = size/2.;
    nwf->m_outside.m_center.ry() = size/2.;
    double scale = (double)size/wf->data.rows;
    nwf->m_outside.m_radius = wf->m_outside.m_radius * scale -1;
    m_wavefronts << nwf;
    nwf->wasSmoothed = false;
    nwf->name = wf->name + "_newsize";
    m_surfaceTools->addWaveFront(nwf->name);
    m_currentNdx = m_wavefronts.size()-1;
    makeMask(nwf);
    generateSurfacefromWavefront(m_currentNdx);

}
void SurfaceManager::changeWavelength( wavefront *wf, double wavelength){
    wavefront *nwf = new wavefront();
    *nwf = *wf;
    nwf->dirtyZerns = true;
    nwf->data = nwf->data * ( wf->lambda/wavelength);
    nwf->lambda = wavelength;
    m_wavefronts << nwf;
    nwf->wasSmoothed = false;
    nwf->name = wf->name + "_newWavelength";
    m_surfaceTools->addWaveFront(nwf->name);
    m_currentNdx = m_wavefronts.size()-1;
    makeMask(nwf);
    generateSurfacefromWavefront(m_currentNdx);
}
void SurfaceManager::flipHorizontal( wavefront *wf){
    cv::Mat newData;
    cv::Mat newMask;
    cv::flip(wf->data, newData, 1);
    cv::flip(wf->mask, newMask, 1);

    wavefront *nwf = new wavefront();
    *nwf = *wf;
    nwf->dirtyZerns = true;
    nwf->m_inside.m_center.rx() = wf->data.cols-1 - wf->m_inside.m_center.x();
    nwf->m_outside.m_center.rx() = wf->data.cols-1 - wf->m_outside.m_center.x();

    nwf->data = newData.clone();
    nwf->mask = newMask.clone();


    nwf->workMask = newMask.clone();
    m_wavefronts << nwf;
    nwf->wasSmoothed = false;
    nwf->name = wf->name + "_FlippedH";
    m_surfaceTools->addWaveFront(nwf->name);
    m_currentNdx = m_wavefronts.size()-1;
    makeMask(nwf);
    generateSurfacefromWavefront(m_currentNdx);
}
void SurfaceManager::flipVertical( wavefront *wf){
    cv::Mat newData;
    cv::Mat newMask;
    cv::flip(wf->data, newData, 0);
    cv::flip(wf->mask, newMask, 0);

    wavefront *nwf = new wavefront();
    *nwf = *wf;
    nwf->dirtyZerns = true;
    nwf->m_inside.m_center.rx() = wf->data.cols-1 - wf->m_inside.m_center.x();
    nwf->m_outside.m_center.rx() = wf->data.cols-1 - wf->m_outside.m_center.x();

    nwf->data = newData.clone();
    nwf->mask = newMask.clone();


    nwf->workMask = newMask.clone();
    m_wavefronts << nwf;
    nwf->wasSmoothed = false;
    nwf->name = wf->name + "_FlippedV";
    m_surfaceTools->addWaveFront(nwf->name);
    m_currentNdx = m_wavefronts.size()-1;
    makeMask(nwf);
    generateSurfacefromWavefront(m_currentNdx);
}
void SurfaceManager::resizeW(int size){
    QList<int> list = m_surfaceTools->SelectedWaveFronts();

    if (list.length() == 0){
        QMessageBox::warning(0, tr("Warning"),
                             tr("No wavefronts have been selected."));

        return;
    }
    QApplication::setOverrideCursor(Qt::WaitCursor);
    foreach(int ndx, list){
        resize(m_wavefronts[ndx], size);
    }
    QApplication::restoreOverrideCursor();
}
void SurfaceManager::changeWavelength(double wavelength){
    QList<int> list = m_surfaceTools->SelectedWaveFronts();
    if (list.length() == 0){
        QMessageBox::warning(0, tr("Warning"),
                             tr("No wavefronts have been selected."));

        return;
    }
    QApplication::setOverrideCursor(Qt::WaitCursor);
    foreach(int ndx, list){
        changeWavelength(m_wavefronts[ndx], wavelength);
    }
    QApplication::restoreOverrideCursor();
}
void SurfaceManager::flipVertical(){
    QList<int> list = m_surfaceTools->SelectedWaveFronts();
    if (list.length() == 0){
        QMessageBox::warning(0, tr("Warning"),
                             tr("No wavefronts have been selected."));

        return;

    }
    QApplication::setOverrideCursor(Qt::WaitCursor);
    foreach (int ndx, list) {
        flipVertical(m_wavefronts[ndx]);
    }
    QApplication::restoreOverrideCursor();
}
void SurfaceManager::flipHorizontal(){
    QList<int> list = m_surfaceTools->SelectedWaveFronts();
    if (list.length() == 0){
        QMessageBox::warning(0, tr("Warning"),
                             tr("No wavefronts have been selected."));

        return;

    }
    QApplication::setOverrideCursor(Qt::WaitCursor);
    foreach (int ndx, list) {
        flipHorizontal(m_wavefronts[ndx]);
    }
    QApplication::restoreOverrideCursor();
}
bool QPointFLessThan(QPointF p1, QPointF p2){
    return p1.x() < p2.x();
}

void SurfaceManager::tiltAnalysis(){
    QSettings set;
    QString path = set.value("mirrorConfigFile").toString();
    QFile fn(path);
    QFileInfo info(fn.fileName());
    QString dd = info.dir().absolutePath();
    QString fName = QFileDialog::getOpenFileName(0,
        tr("Select a zerns.csv file"), dd + "//Zerns.csv");

    if (fName.isEmpty())
        return;
    QFile f(fName);
    QTextStream in(&f);
    QFileInfo info2(f);

    QList<QPointF> xvals;
    QList<QPointF> yvals;

    if (f.open(QIODevice::ReadOnly)) {
        QString line;
        do {
            line = in.readLine();
            if (line.size() == 0)
                continue;
            if (line[0] == '#')
                continue;
            QStringList data = line.split(',');
            if (!data[0].contains("/")){
                data[0] = info2.absoluteDir().dirName() + "/"+ data[0];
            }
            xvals << QPointF(data[2].toDouble(), data[5].toDouble());
            yvals << QPointF(data[3].toDouble(), data[6].toDouble());


        } while (!line.isNull());
    }



   cv::Mat xline;
   //cv::fitLine(xvals.toVector().toStdVector(), xline, CV_DIST_L2, 0,.01,.01);
   std::sort(xvals.begin(), xvals.end(), QPointFLessThan);
   std::sort(yvals.begin(), yvals.end(), QPointFLessThan);
   QwtPlot *pl1 = new QwtPlot();
   pl1->resize(800,600);
   pl1->insertLegend( new QwtLegend() , QwtPlot::TopLegend);
   pl1->setAxisTitle( QwtPlot::yLeft, "astig" );
   pl1->setAxisTitle(QwtPlot::xBottom, "tilt");
   pl1->setTitle(QString("tilt vs Astig %1 samples").arg(xvals.length()));
   QwtPlotGrid *grid = new QwtPlotGrid();
   grid->attach(pl1);
   QwtPlotCurve *xTilt = new QwtPlotCurve("X");
   QwtPlotCurve *yTilt = new QwtPlotCurve("y");
   xTilt->setStyle(QwtPlotCurve::Dots);
   yTilt->setStyle(QwtPlotCurve::Dots);
   xTilt->setPen(Qt::red,4);
   yTilt->setPen(Qt::blue,4);
   xTilt->setSamples(xvals.toVector());
   yTilt->setSamples(yvals.toVector());
   xTilt->attach(pl1);
   yTilt->attach(pl1);
   pl1->show();
}
