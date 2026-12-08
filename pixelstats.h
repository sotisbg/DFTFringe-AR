#ifndef PIXELSTATS_H
#define PIXELSTATS_H

#include <QWidget>
#include <QShowEvent>
#include <QHideEvent>
#include <QImage>
#include <opencv2/opencv.hpp>
#include "wavefront.h"
#include <qwt_plot.h>
#include <QScrollArea>
#include <qwt_plot_marker.h>
#include <QDoubleSpinBox>

namespace Ui {
class pixelStats;
}

class pixelStats : public QWidget
{
    Q_OBJECT

public:
    explicit pixelStats(QWidget *parent = 0);
    ~pixelStats();
    void setData(const wavefront *w);
    // Native, square, undistorted slope-error circle - for the PDF report to
    // compose itself from, instead of rendering (and resizing) the live,
    // interactive widget.
    QImage slopeImage() const;
    QString slopeCaption() const;
    QwtPlot *histoPlot() const;
protected:
    void showEvent(QShowEvent *e) override;
    void hideEvent(QHideEvent *e) override;
private slots:
    void bounds_valueChanged();

    void on_fit_clicked(bool checked);

    void on_radioButton_2_clicked();

    void on_minmaxloc_clicked(bool checked);

    void on_arcSecs_valueChanged(double arg1);

private:
    Ui::pixelStats *ui;
    const wavefront *m_wf = nullptr;
    cv::Mat mask;
    void updateHisto();
    // The PV lines placed by themselves (decided 8.12.2026): on each side where the
    // smoothed histogram, going out from its peak, falls below m_peakPct % of the peak,
    // but with at most m_capPct % of the pixels outside a line.
    void autoBounds();
    void autoBoundsChanged();
    QDoubleSpinBox *m_peakPct;
    QDoubleSpinBox *m_capPct;
    double m_hmin = 0., m_hmax = 0.;   // range of workData inside workMask
    void updateSurface();
    QScrollArea *scrollArea;
    double slopeLimitArcSec;
    QImage m_slopeImage;
    QSize m_shownSize;   // window size to restore when shown again
};

class QPoint;
class QCustomEvent;

class CanvasPicker: public QObject
{
    Q_OBJECT
public:
    CanvasPicker( QwtPlot *plot );
    virtual bool eventFilter( QObject *, QEvent * );

    virtual bool event( QEvent * );
signals:
    void markerMoved();

private:
    void select( QPoint  );
    void move( QPoint  );
    void release();

    void shiftCurveCursor();

    QwtPlot *plot();
    const QwtPlot *plot() const;

    QwtPlotMarker *d_selectedMarker;

};
#endif // PIXELSTATS_H
