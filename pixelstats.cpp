#include "pixelstats.h"
#include "ui_pixelstats.h"
#include <qwt_plot.h>
#include <qwt_plot_histogram.h>
#include <qwt_plot_marker.h>
#include <QDebug>
#include <QScreen>
#include <QTextDocument>
#include <QScrollBar>
#include <QVBoxLayout>
#include <qapplication.h>
#include <qevent.h>
#include <qwhatsthis.h>
#include <qpainter.h>
#include <qwt_symbol.h>
#include <qwt_scale_map.h>
#include <qwt_plot_canvas.h>
#include <qwt_plot_curve.h>
#include <qwt_plot_directpainter.h>
#include <qwt_text.h>
#include <qwt_plot_textlabel.h>
#include <opencv2/core/core.hpp>
#include <opencv2/highgui/highgui.hpp>
#include <opencv2/imgproc/imgproc.hpp>
#include "wavefront.h"
#include "math.h"
#include "utils.h"
#include <QSettings>
#include <QLabel>
#include <algorithm>
#include <vector>
double g_lb, g_ub;
int idx = -1;   // ndx of which marker is being moved by mouse.
QwtPlotMarker* g_lbMarker;
QwtPlotMarker* g_centerMarker;
QwtPlotMarker* g_ubMarker;
QwtPlotTextLabel* g_pvLabel = nullptr;

// Large PV caption pinned to the right-hand (empty) part of the histogram canvas,
// so it never sits on top of the graph's peak.
static void setPvLabel(double pv)
{
    if (!g_pvLabel)
        return;
    QwtText t(QString("PV %1").arg(pv, 0, 'f', 3));
    QFont f = t.font();
    f.setPointSize(18);
    f.setBold(true);
    t.setFont(f);
    t.setRenderFlags(Qt::AlignRight | Qt::AlignTop);
    g_pvLabel->setText(t);
}
CanvasPicker::CanvasPicker( QwtPlot *plot ):
    QObject( plot ),
    d_selectedMarker( NULL )

{
    QwtPlotCanvas *canvas = qobject_cast<QwtPlotCanvas *>( plot->canvas() );
    canvas->installEventFilter( this );

    // We want the focus, but no focus rect. The
    // selected point will be highlighted instead.

    canvas->setFocusPolicy( Qt::StrongFocus );
#ifndef QT_NO_CURSOR
    canvas->setCursor( Qt::PointingHandCursor );
#endif
    canvas->setFocusIndicator( QwtPlotCanvas::ItemFocusIndicator );
    canvas->setFocus();

    const char *text =
        "All points can be moved using the left mouse button "
        "or with these keys:\n\n"
        "- Up:\t\tSelect next curve\n"
        "- Down:\t\tSelect previous curve\n"
        "- Left, �-�:\tSelect next point\n"
        "- Right, �+�:\tSelect previous point\n"
        "- 7, 8, 9, 4, 6, 1, 2, 3:\tMove selected point";
    canvas->setWhatsThis( text );

    shiftCurveCursor();
}

QwtPlot *CanvasPicker::plot()
{
    return qobject_cast<QwtPlot *>( parent() );
}

const QwtPlot *CanvasPicker::plot() const
{
    return qobject_cast<const QwtPlot *>( parent() );
}

bool CanvasPicker::event( QEvent *ev )
{
    if ( ev->type() == QEvent::User )
    {
        return true;
    }
    return QObject::event( ev );
}

bool CanvasPicker::eventFilter( QObject *object, QEvent *event )
{
    if ( plot() == NULL || object != plot()->canvas() )
        return false;

    switch( event->type() )
    {
        case QEvent::FocusIn:
        {
            break;
        }
        case QEvent::FocusOut:
        {
            break;
        }
        case QEvent::Paint:
        {
            QApplication::postEvent( this, new QEvent( QEvent::User ) );
            break;
        }
        case QEvent::MouseButtonPress:
        {
            const QMouseEvent *mouseEvent = static_cast<QMouseEvent *>( event );
            select( mouseEvent->pos() );
            return true;
        }
        case QEvent::MouseMove:
        {
            const QMouseEvent *mouseEvent = static_cast<QMouseEvent *>( event );

            move( mouseEvent->pos() );
            return true;
        }


        default:
            break;
    }

    return QObject::eventFilter( object, event );
}

// Select the point at a position. If there is no point
// deselect the selected point

void CanvasPicker::select( QPoint pos )
{
    QwtPlotMarker *mark = NULL;
    double dist = 10e10;

    double px = pos.x();


    const QwtPlotItemList& itmList = plot()->itemList();

    for ( QwtPlotItemIterator it = itmList.begin();
        it != itmList.end(); ++it )
    {
        if ( ( *it )->rtti() == QwtPlotItem::Rtti_PlotMarker ){

            QwtPlotMarker *m = static_cast<QwtPlotMarker *>( *it );

            const QwtScaleMap xMap = plot()->canvasMap(2);

            const double cx = xMap.transform( m->xValue());

            double d = px - cx;

            if ( abs(d) < 10 )
            {

                mark = m;
                if (m->xValue() == g_lb){
                    idx = 0;
                    dist = d;

                    break;
                }
                else if (m->xValue() == g_ub){
                    idx = 1;
                    dist = d;

                    break;
                }
                else idx = -1;
            }
        }
    }

    d_selectedMarker = NULL;


    if ( mark && dist < 10 ) // 10 pixels tolerance
    {
        d_selectedMarker = mark;
    }
}



// Move the selected point
void CanvasPicker::move( QPoint pos )
{
    if ( !d_selectedMarker )
        return;

    double x = plot()->invTransform(d_selectedMarker->xAxis(), pos.x() );

    d_selectedMarker->setXValue(x);
    if (idx ==0){
        g_lb = d_selectedMarker->xValue();
        d_selectedMarker->setLabel( QString("%1").arg(x, 0, 'f') ) ;

    }
    else {
        g_ub = d_selectedMarker->xValue();
        d_selectedMarker->setLabel( QString("%1").arg(x, 0, 'f') ) ;
    }
    g_centerMarker->setXValue( (g_ub + g_lb)/2.);
    setPvLabel(g_ub - g_lb);

    /*
       Enable QwtPlotCanvas::ImmediatePaint, so that the canvas has been
       updated before we paint the cursor on it.
     */
    QwtPlotCanvas *plotCanvas =
        qobject_cast<QwtPlotCanvas *>( plot()->canvas() );

    plotCanvas->setPaintAttribute( QwtPlotCanvas::ImmediatePaint, true );
    plot()->replot();
    plotCanvas->setPaintAttribute( QwtPlotCanvas::ImmediatePaint, false );

    emit markerMoved();
}


// Select the next/previous curve
void CanvasPicker::shiftCurveCursor()
{
    QwtPlotItemIterator it;

    const QwtPlotItemList &itemList = plot()->itemList();

    QwtPlotItemList curveList;
    for ( it = itemList.begin(); it != itemList.end(); ++it )
    {
        if ( ( *it )->rtti() == QwtPlotItem::Rtti_PlotMarker )
            curveList += *it;
    }
    /*
    if ( curveList.isEmpty() )
        return;

    it = curveList.begin();

    if ( d_selectedMark )
    {
        for ( it = curveList.begin(); it != curveList.end(); ++it )
        {
            if ( d_selectedCurve == *it )
                break;
        }
        if ( it == curveList.end() ) // not found
            it = curveList.begin();

        const bool up = true;
        if ( up )
        {
            ++it;
            if ( it == curveList.end() )
                it = curveList.begin();
        }
        else
        {
            if ( it == curveList.begin() )
                it = curveList.end();
            --it;
        }
    }

    d_selectedPoint = 0;
    d_selectedCurve = static_cast<QwtPlotCurve *>( *it );
    */
}


/********************************************************************************
 * Pixel stats class
 *
 * ******************************************************************************/
pixelStats::pixelStats(QWidget *parent) :
    QWidget(parent),
    ui(new Ui::pixelStats), slopeLimitArcSec(1.)
{
    ui->setupUi(this);
    ui->splitter->setHandleWidth(6);
    ui->splitter->setStyleSheet("QSplitter::handle {background-color: lightblue; border: 2px solid #777; border-radius: 4px;}");
    ui->image->setSizePolicy(QSizePolicy::Ignored, QSizePolicy::Ignored);
    ui->image->setScaledContents(true);
    scrollArea = new QScrollArea();
    scrollArea->setWidget(ui->image);
    ui->verticalLayout->addWidget(scrollArea);

    // the two numbers the PV lines are placed by, to the right of the histogram
    {
        QSettings set;
        QWidget *box = new QWidget(this);
        QVBoxLayout *bl = new QVBoxLayout(box);
        bl->setContentsMargins(4, 0, 0, 0);
        QLabel *l1 = new QLabel("Lines at\n% of peak", box);
        m_peakPct = new QDoubleSpinBox(box);
        m_peakPct->setRange(0.1, 50.);
        m_peakPct->setDecimals(1);
        m_peakPct->setSingleStep(0.5);
        m_peakPct->setSuffix(" %");
        m_peakPct->setValue(set.value("pixel histogram peak pct", 5.).toDouble());
        m_peakPct->setToolTip("Each PV line is put where the smoothed histogram, going out from its peak, "
                              "falls below this share of the peak height.");
        QLabel *l2 = new QLabel("At most\n% pixels cut\nper side", box);
        m_capPct = new QDoubleSpinBox(box);
        m_capPct->setRange(0., 25.);
        m_capPct->setDecimals(1);
        m_capPct->setSingleStep(0.5);
        m_capPct->setSuffix(" %");
        m_capPct->setValue(set.value("pixel histogram cap pct", 1.5).toDouble());
        m_capPct->setToolTip("Never more than this share of the pixels outside a line, on either side.");
        bl->addWidget(l1);
        bl->addWidget(m_peakPct);
        bl->addWidget(l2);
        bl->addWidget(m_capPct);
        bl->addStretch(1);
        ui->horizontalLayout->addWidget(box);
        connect(m_peakPct, QOverload<double>::of(&QDoubleSpinBox::valueChanged), this, [this](double v){
            QSettings().setValue("pixel histogram peak pct", v);
            autoBoundsChanged();
        });
        connect(m_capPct, QOverload<double>::of(&QDoubleSpinBox::valueChanged), this, [this](double v){
            QSettings().setValue("pixel histogram cap pct", v);
            autoBoundsChanged();
        });
    }
    scrollArea->setWidgetResizable(true);
    CanvasPicker *cp = new CanvasPicker(ui->histo);
    connect(cp,&CanvasPicker::markerMoved, this,&pixelStats::bounds_valueChanged);

    setWindowFlags(    Qt::WindowStaysOnTopHint);

}

pixelStats::~pixelStats()
{
    delete ui;


}

void pixelStats::showEvent(QShowEvent *e)
{
    // The slope image label is adjustSize()d to its native size while hidden,
    // which stretched the window the next time it was opened. Put back the size
    // it had when it was last closed.
    if (m_shownSize.isValid())
        resize(m_shownSize);
    QWidget::showEvent(e);
}

void pixelStats::hideEvent(QHideEvent *e)
{
    if (!e->spontaneous())
        m_shownSize = size();
    QWidget::hideEvent(e);
}

void pixelStats::setData(const wavefront *w){
   const QSize keep = size();
   m_wf = w;
   // The range of the pixels of the mirror only: wf->min/max come from minMaxIdx() over
   // the whole matrix, the pixels outside the mask included.
   m_hmin = m_wf->min;
   m_hmax = m_wf->max;
   if (!m_wf->workData.empty() && m_wf->workMask.size() == m_wf->workData.size() &&
       cv::countNonZero(m_wf->workMask) > 0)
       cv::minMaxLoc(m_wf->workData, &m_hmin, &m_hmax, 0, 0, m_wf->workMask);
   autoBounds();

   updateSurface();
   updateHisto();
   if (isVisible())
       resize(keep);
}

QImage pixelStats::slopeImage() const{
    return m_slopeImage;
}

QString pixelStats::slopeCaption() const{
    // ui->label_2's text is rich-text ("<b>...</b>"); give back plain text since
    // the report draws it itself, in its own bold font.
    QTextDocument doc;
    doc.setHtml(ui->label_2->text());
    return doc.toPlainText();
}

QwtPlot *pixelStats::histoPlot() const{
    return ui->histo;
}
cv::Mat mat2gray(const cv::Mat& src)
{
    cv::Mat dst;
    cv::normalize(src, dst, 0.0, 255.0, cv::NORM_MINMAX, CV_8U);

    return dst;
}

cv::Mat slope(const wavefront * wf){
    int half = wf->data.cols/2;
    cv::Mat gradx = cv::Mat::zeros(wf->data.rows,wf->data.cols, CV_64FC1);
    cv::Mat grady = cv::Mat::zeros(wf->data.rows,wf->data.cols, CV_64FC1);
    cv::Mat mag;
    cv::Mat avgX = gradx.clone();
    cv::Mat avgY = grady.clone();
    double wAdjust = outputLambda/wf->lambda;
    double mmPerPixel = wf->diameter/(2 * (wf->m_outside.m_radius));
    double wavePerPixel = wAdjust* (mmPerPixel)/
                                (wf->lambda * 1.e-6);
    int pixelsPerInch = 1.;//12 /mmPerPixel;
    int dist =1;//pixelsPerInch/2;


    const double radToArcSec = 206265.;

    for (int y = 0; y < wf->data.rows; ++y){
        for (int x = 0; x < wf->data.cols; ++x){
            double avg = 0;
            if (wf->workMask.at<uint8_t>(y,x) && (x + pixelsPerInch) < wf->workData.cols   &&
                    wf->workMask.at<uint8_t>(y,x+pixelsPerInch)){
                for (int i = 0; i < pixelsPerInch; ++i){
                        avg += wf->workData(y,x+i);
                }
                avgX.at<double>(y,x) = avg/pixelsPerInch;

            }
        }
    }

    for (int x = 0; x < wf->data.cols; ++x){
        for (int y = 0; y < wf->data.rows; ++y){
            double avg = 0;

            if (wf->workMask.at<uint8_t>(y,x) && (y + pixelsPerInch) < wf->workData.rows   &&
                    wf->workMask.at<uint8_t>(y + pixelsPerInch,x)){
                for (int i = 0; i < pixelsPerInch; ++i){
                    avg += wf->workData(y+i,x);
                }
                avgY.at<double>(y,x) = avg/pixelsPerInch;

            }
        }
    }
    for(int y = 0; y < wf->data.rows-1; ++y){

         for (int x = 0; x < wf->data.cols-1; ++x){
            if (wf->workMask.at<uint8_t>(y,x) && x+dist < wf->data.cols && wf->workMask.at<uint8_t>(y,x+1)){
                double h  = avgX.at<double>(y,x ) - avgX.at<double>(y,x+dist);
                if ( y == half){

                }
                double slope = atan2( h, wavePerPixel) * radToArcSec;
                gradx.at<double>(y,x) = fabs(slope);

            }
            else{
                gradx.at<double>(y,x) = 0.;
            }
            if (wf->workMask.at<uint8_t>(y,x) && y+dist < wf->data.rows && wf->workMask.at<uint8_t>(y+1,x)){
                double h = avgY.at<double>(y,x ) - avgY.at<double>(y+dist,x);
                double slope = atan2(h, wavePerPixel) * radToArcSec;
                grady.at<double>(y,x) = fabs(slope);
            }
            else{
                grady.at<double>(y,x) = 0.;
            }
        }
    }

    cv::magnitude(gradx, grady, mag);
    //cv::imshow("gradx", mat2gray(mag));
    //cv::waitKey(1);
    mag.copyTo(mag, wf->workMask);
/*
    QwtPlot *pl = new QwtPlot();
    QwtPlotCurve *curve1 = new QwtPlotCurve("middle");
    QPolygonF points1;

    for (int x = 0; x < mag.cols; ++x){

        points1 << QPointF(x, gradx.at<double>(half,x));
        //qDebug() << points1.last().y();
    }

    curve1->setSamples(points1);
    curve1->attach(pl);
    curve1->setPen( Qt::red);
    pl->replot();
    pl->show();
*/
    return mag;
}

void pixelStats::updateSurface(){
    try {
        cv::Mat sur = cv::Mat::zeros(m_wf->data.rows, m_wf->data.cols, CV_8UC3);
        double ub,lb;
        ub = g_ub;
        lb = g_lb;

        for (int x = 0; x < sur.cols; ++x){
            for (int y = 0; y < sur.rows; ++y){
                double v = m_wf->workData.at<double>(y,x);
                if (m_wf->workMask.at<uint8_t>(y,x)){
                    if (v > ub){
                        sur.at<cv::Vec3b>(y,x) =cv::Vec3b(255,0,0);
                    }
                    else if (v < lb){
                        sur.at<cv::Vec3b>(y,x) = cv::Vec3b(0,0,255);
                    }
                    else sur.at<cv::Vec3b>(y,x) = cv::Vec3b(220,220,220);
                }
            }
        }
        if (true){
            cv::Mat mag = slope(m_wf);

            //cv::imshow("mag", mat2gray(mag));
            //cv::waitKey(1);

            double vmin,vmax;

            cv::minMaxLoc(mag, &vmin, &vmax,0,0, m_wf->workMask);

            for (int x = 0; x < sur.cols; ++x){
                for (int y = 0; y < sur.rows; ++y){
                    double v = mag.at<double>(y,x);
                    if (m_wf->workMask.at<uint8_t>(y,x)){
                        if (fabs(v) > slopeLimitArcSec){
                            int c = 255 -125 * (fabs(v)-slopeLimitArcSec)/vmax;
                            sur.at<cv::Vec3b>(y,x) =cv::Vec3b(c,c,0);
                        }
                        else mag.at<double>(y,x) = 0;
                    }
                }
            }


            if (ui->minmaxloc->isChecked()){
                double minv,maxv;
                cv::Point minp,maxp;
                cv::minMaxLoc(m_wf->workData, &minv,&maxv, &minp,&maxp, m_wf->workMask );

                cv::circle(sur, maxp, 10, cv::Scalar(255,0,0));
                cv::circle(sur, minp, 10, cv::Scalar(0,0,255));
            }
            cv::flip(sur,sur,0);



            QImage tmp = QImage((uchar*)sur.data,
                                sur.cols,
                                sur.rows,
                                sur.step,
                                QImage::Format_RGB888).copy();
            m_slopeImage = tmp;

            //ui->image->resize(m_wf->data.cols, m_wf->data.rows);
            // set a scaled pixmap to a w x h window keeping its aspect ratio
            ui->image->setPixmap(QPixmap::fromImage(tmp));//.scaled(labelSize, Qt::KeepAspectRatio)));
            if (!ui->fit->isChecked())
                ui->image->adjustSize();

        }
    }
    catch (const std::bad_alloc &ex)
    {
        // clean up here, e.g. save the session
        // and close all config files.
        qDebug() << ex.what();

    }
    return;
}

void pixelStats::autoBounds(){
    g_ub = m_hmin + (m_hmax - m_hmin) * .9;     // the old placing, if nothing better
    g_lb = m_hmin + (m_hmax - m_hmin) * .1;
    if (!(m_hmax > m_hmin) || m_wf->workMask.size() != m_wf->workData.size())
        return;
    std::vector<double> v;
    v.reserve(m_wf->workData.rows * m_wf->workData.cols);
    for (int y = 0; y < m_wf->workData.rows; ++y)
        for (int x = 0; x < m_wf->workData.cols; ++x)
            if (m_wf->workMask.at<uint8_t>(y, x))
                v.push_back(m_wf->workData.at<double>(y, x));
    if (v.size() < 1000)
        return;

    // 1000 bins over the range, smoothed with a running mean of 15 bins
    const int nb = 1000, half = 7;
    const double w = (m_hmax - m_hmin) / nb;
    std::vector<double> h(nb, 0.), hs(nb, 0.);
    for (double x : v)
        ++h[std::min(nb - 1, std::max(0, (int)((x - m_hmin) / w)))];
    for (int i = 0; i < nb; ++i){
        double s = 0.;
        for (int j = i - half; j <= i + half; ++j)
            if (j >= 0 && j < nb)
                s += h[j];
        hs[i] = s / (2 * half + 1);
    }
    const int pk = (int)(std::max_element(hs.begin(), hs.end()) - hs.begin());
    const double thr = hs[pk] * m_peakPct->value() / 100.;
    int il = pk, iu = pk;
    while (il > 0 && hs[il - 1] >= thr)
        --il;
    while (iu < nb - 1 && hs[iu + 1] >= thr)
        ++iu;
    double lb = m_hmin + il * w;            // outer edges of the last bins above the threshold
    double ub = m_hmin + (iu + 1) * w;

    // no more than m_capPct % of the pixels outside a line
    const size_t n = v.size();
    size_t k = (size_t)(m_capPct->value() / 100. * n);
    if (k > n / 2 - 1)
        k = n / 2 - 1;
    std::nth_element(v.begin(), v.begin() + k, v.end());
    const double pLow = v[k];
    std::nth_element(v.begin(), v.begin() + (n - 1 - k), v.end());
    const double pHigh = v[n - 1 - k];
    g_lb = std::min(lb, pLow);
    g_ub = std::max(ub, pHigh);
}

void pixelStats::autoBoundsChanged(){
    if (!m_wf)
        return;
    autoBounds();
    updateSurface();
    updateHisto();
}

void  pixelStats::updateHisto(){
    if ((float)(m_hmin) == (float)(m_hmax))
        return;
    ui->histo->detachItems( QwtPlotItem::Rtti_PlotCurve);
    ui->histo->detachItems( QwtPlotItem::Rtti_PlotMarker);
    ui->histo->detachItems(QwtPlotItem::Rtti_PlotItem);

    int hbins = 1000; // make histogram with 1000 bins
    int histSize[] = {hbins};

    cv::Mat hist;

    cv::Mat values;
    cv::Mat mask;
    m_wf->workData.convertTo(values, CV_32F);
    m_wf->workMask.convertTo(mask, CV_8U);


    float hranges[] = { (float)m_hmin, (float)m_hmax};
    const float* ranges[] = { hranges };
    int channels[] = { 0 };
    cv::calcHist( &values, 1, channels, m_wf->workMask, // do not use mask
             hist, 1, histSize, ranges,
             true, // the histogram is uniform
             false );
    double maxVal=0;
    minMaxLoc(hist, 0, &maxVal, 0, 0);


    double histInterval = (m_hmax - m_hmin)/hbins;
    QwtPlotHistogram *histPlot = new QwtPlotHistogram("Wave Fronts PV");
    histPlot->setStyle(QwtPlotHistogram::Columns);
    QVector<QwtIntervalSample> histData;

    for (int i = 0; i < hbins; ++i){
        QwtInterval interv(m_hmin + (i) * histInterval, m_hmin + (i+1)*histInterval);

        histData << QwtIntervalSample((double)(hist.at<float>(i)),interv);

    }

    histPlot->setSamples(histData);
    histPlot->attach(ui->histo);
    ui->histo->setAxisTitle(QwtPlot::xBottom,"Error in waves on wavefront");
    ui->histo->setTitle("");
    //  ...a vertical line at upper bound
    QwtPlotMarker *muY = g_ubMarker = new QwtPlotMarker();
    muY->setLineStyle( QwtPlotMarker::VLine );
    muY->setLinePen( Qt::red, 1 );

    double ub = g_ub;
    muY->setLabel( QString("%1").arg(ub, 0 , 'f') ) ;
    muY->setXValue(ub );
    muY->attach( ui->histo);
    histPlot->setSamples(histData);
    histPlot->attach(ui->histo);
    ui->histo->setAxisTitle(QwtPlot::xBottom,"error waves");
    ui->histo->setTitle("");

    //  ...a vertical line at lower bound
    QwtPlotMarker *mlY = g_lbMarker = new QwtPlotMarker();
    mlY->setLineStyle( QwtPlotMarker::VLine );
    mlY->setLinePen( Qt::blue, 1 );

    double lb = g_lb;
    mlY->setLabel( QString("%1").arg(lb, 0 , 'f') ) ;
    mlY->setXValue(lb );
    mlY->attach( ui->histo);

    QwtPlotMarker *lab = g_centerMarker = new QwtPlotMarker();
    lab->setLineStyle( QwtPlotMarker::VLine );
    lab->setLinePen(Qt::black,0, Qt::DotLine);
    lab->setXValue((ub+lb)/2.);
    lab->attach(ui->histo);

    g_pvLabel = new QwtPlotTextLabel();
    g_pvLabel->setMargin(10);
    setPvLabel(ub - lb);
    g_pvLabel->attach(ui->histo);


    //wftHistogram->resize(640,480);
    ui->histo->replot();
    QList<int> sizes;
    sizes << 200 << 500;
    ui->splitter->setSizes(sizes);
}



void pixelStats::bounds_valueChanged()
{
    updateSurface();
}

void pixelStats::on_fit_clicked(bool /*checked*/)
{
    scrollArea->setWidgetResizable(true);

    //ui->image->resize(m_wf->data.cols/2, m_wf->data.rows/2);
    //const QPixmap *p = ui->image->pixmap();
    //ui->image->setPixmap(p->scaled(ui->image->size(), Qt::KeepAspectRatio, Qt::SmoothTransformation));
    //ui->image->adjustSize();
    //ui->image->resize(ui->image->pixmap()->size());
}

void pixelStats::on_radioButton_2_clicked()
{
    scrollArea->setWidgetResizable(false);
    ui->image->adjustSize();

}

void pixelStats::on_minmaxloc_clicked(bool /*checked*/)
{
    updateSurface();
}

void pixelStats::on_arcSecs_valueChanged(double arg1)
{
    slopeLimitArcSec = arg1;
    updateSurface();
}
