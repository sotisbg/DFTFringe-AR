#include <QDebug>
#include <opencv2/opencv.hpp>
#include "Circleoutline.h"

#if defined(_WIN32)
#include <Windows.h>
#define WIDTH 12
#define DIV 1048576ull

long showmem(const QString & /*title*/){

    //qDebug () << title;
    MEMORYSTATUSEX statex;
    statex.dwLength = sizeof (statex);
    GlobalMemoryStatusEx (&statex);
         return statex.ullAvailVirtual/DIV;
    qDebug() <<QString("%1% in use.").arg(statex.dwMemoryLoad, WIDTH);

     qDebug() <<QString("%1 free  MB of physical memory.").arg(
              statex.ullAvailPhys/DIV, WIDTH);


     qDebug() <<QString("%1 free  MB of paging file.").arg(
              statex.ullAvailPageFile/DIV, WIDTH);
     qDebug() <<QString("%1 total MB of virtual memory.").arg(
              statex.ullTotalVirtual/DIV, WIDTH);
     qDebug() <<QString("%1 free  MB of virtual memory.").arg(
              statex.ullAvailVirtual/DIV, WIDTH);

     return statex.ullAvailVirtual/DIV;
}
#else
int showmem(const QString&){return 1000;}
#endif



/*
void debugshow(const cv::Mat &m) {
    // PLEASE DON'T DELETE
    // outputs do debug stream several key areas of a matrix - mainly helps figure out where the edge of the data is
    int height = m.rows;
    int width = m.cols;

    int y=height/2;
    int count_zeros=0;
    int data_index=0;
    double data[6];
    for(int x=0;x<width;x++) {
        double val = m.at<double>(y,x);
        if (val == 0.0) {
            count_zeros++;
            continue;
        }
        data[data_index++]=val;
        if (data_index>=5)
            break;
    }

    spdlog::get("logger")->debug("middle zeros: {} data {} {} {} {} {}", count_zeros, data[0], data[1], data[2], data[3], data[4]  );

    y=height/3;
    count_zeros=0;
    data_index=0;
    for(int x=0;x<width;x++) {
        double val = m.at<double>(y,x);
        if (val == 0.0) {
            count_zeros++;
            continue;
        }
        data[data_index++]=val;
        if (data_index>=5)
            break;
    }

    y--;
    count_zeros=0;
    data_index=0;
    for(int x=0;x<width;x++) {
        double val = m.at<double>(y,x);
        if (val == 0.0) {
            count_zeros++;
            continue;
        }
        data[data_index++]=val;
        if (data_index>=5)
            break;
    }

    spdlog::get("logger")->debug("third0 zeros: {} data {} {} {} {} {}", count_zeros, data[0], data[1], data[2], data[3], data[4]  );

    y--;
    count_zeros=0;
    data_index=0;
    for(int x=0;x<width;x++) {
        double val = m.at<double>(y,x);
        if (val == 0.0) {
            count_zeros++;
            continue;
        }
        data[data_index++]=val;
        if (data_index>=5)
            break;
    }

    spdlog::get("logger")->debug("third1 zeros: {} data {} {} {} {} {}", count_zeros, data[0], data[1], data[2], data[3], data[4]  );

    //
    // right side
    //

    y = height/3;
    count_zeros=0;
    for(int x=width;x>0;x--) {
        double val = m.at<double>(y,x);
        if (val == 0.0) {
            count_zeros++;
            continue;
        }
        else break;
    }

    spdlog::get("logger")->debug("third0 right side zeros: {} ", count_zeros);

    y--;
    count_zeros=0;
    for(int x=width;x>0;x--) {
        double val = m.at<double>(y,x);
        if (val == 0.0) {
            count_zeros++;
            continue;
        }
        else break;
    }

    spdlog::get("logger")->debug("third1 right side zeros: {} ", count_zeros);

    y--;
    count_zeros=0;
    for(int x=width;x>0;x--) {
        double val = m.at<double>(y,x);
        if (val == 0.0) {
            count_zeros++;
            continue;
        }
        else break;
    }

    spdlog::get("logger")->debug("third2 right side zeros: {} ", count_zeros);

    //
    // inside circle
    //

    y=height/2;
    int x=width/2;
    int min,max;
    while(x>0 && m.at<double>(y,x) == 0.0)x--;
    min = x;
    x=width/2;
    while(x<width && m.at<double>(y,x) == 0.0)x++;
    max = x;
    spdlog::get("logger")->debug("middle left/right side zeros: {} {} ", min, max);

    y=height/3;
    x=width/2;
    while(x>0 && m.at<double>(y,x) == 0.0)x--;
    min = x;
    x=width/2;
    while(x<width && m.at<double>(y,x) == 0.0)x++;
    max = x;
    spdlog::get("logger")->debug("third0 left/right side zeros: {} {} ", min, max);

    y--;
    x=width/2;
    while(x>0 && m.at<double>(y,x) == 0.0)x--;
    min = x;
    x=width/2;
    while(x<width && m.at<double>(y,x) == 0.0)x++;
    max = x;
    spdlog::get("logger")->debug("third1 left/right side zeros: {} {} ", min, max);

    y--;
    x=width/2;
    while(x>0 && m.at<double>(y,x) == 0.0)x--;
    min = x;
    x=width/2;
    while(x<width && m.at<double>(y,x) == 0.0)x++;
    max = x;
    spdlog::get("logger")->debug("third2 left/right side zeros: {} {} ", min, max);


}

*/


void CropGaussianBlur(const cv::Mat &in_, cv::Mat &out, int kernelSize, const CircleOutline &outside, const CircleOutline &center)
{
    // Warning - this function is extremely sensitive to getting the mask off by even just a few pixels out of all 360k or so.  The mask
    // must be perfect to every last pixel.  If the outer mask zeros some valid pixels we get a turned edge.  Very visible in the 3d view.
    // if it's off the other way you will see some pixels at level 0 outside of the wavefront.  Either error messes up foucault and
    // ronchi simulations

    // Right now we shrink outer outline by 2 pixels and enlarge inner outline by 1 pixel. As far as I can tell, this is an arbitrary
    // hack.  These values should at a minimum be in some constant somewhere or better, part of the outline class or maybe we should
    // get rid of these alltogether?  For now, know that if you mess with it one one place in DFTFringe, you have to mess with it
    // in other places as well.


    // first we make a mask - with ones where the data is and zeros where there is no data.  So if 0 is black it will be a white donut
    // using outside and center outlines (often center outline has radius zero so then a disk instead of a donut)
    // we also zero out the input data which probably is already zeroed but we can't take that chance particularly if there were wavefronts averaged
    // because the average feature fills in the center and outside the outer outline.

    cv::Mat in = in_.clone();
    const int height = in.rows;
    const int width = in.cols;
    cv::Mat mask = cv::Mat::ones(height,width,CV_64F);

    //
    // outer circle of mask
    //

    double cx = outside.m_center.x();
    double cy = outside.m_center.y();
    double radius2 = (outside.m_radius-2)*(outside.m_radius-2);
    for (int x=0; x<width; x++) {
        double dx = (cx-x)*(cx-x);
        for (int y=0; y<height; y++) {
            double dy = (cy-y)*(cy-y);
            // Keep boundary pixels inside, consistent with fillCircle() mask creation.
            if ((dx+dy) > radius2) {
                mask.at<double>(y,x) = 1e-5; // can't use zero or we get divide by zero issues later (in cells we don't care about)
                in.at<double>(y,x) = 0;
            }
        }
    }

    //
    // inner circle of mask
    //

    cx = center.m_center.x();
    cy = center.m_center.y();
    radius2 = (center.m_radius+1)*(center.m_radius+1);
    if (center.m_radius > 0) {
        for (int x=0; x<width; x++) {
            double dx = (cx-x)*(cx-x);
            for (int y=0; y<height; y++) {
                double dy = (cy-y)*(cy-y);
                if ((dx+dy) <= radius2) {
                    mask.at<double>(y,x) = 1e-5; // can't use zero or we get divide by zero issues later (in cells we don't care about)
                    in.at<double>(y,x) = 0;
                }
            }
        }
    }



    // these next 3 lines of code are brilliant and from chatgpt but I get it completely.  But it's very hard to explain without pictures.
    // here's an attempt: When you are getting the gaussian blur of a pixel near the edge (near the edge of the mirror or other mask edge) you are adding
    // up a bunch of points convolved (multiplied) by the kernel shape.  But the pixels outside the mask should be ignored. and because the kernel is
    // normalized (adds up to 1) you normally don't have to divide by the sum of the kernel values. but you don't want to use the kernel values for points outside
    // the mirror edge so we set those to zero in the "in" matrix in code above (and you sort of haven't used them because they are all multiplied by zero) but
    // in this case you need to divide by the kernel values that fall inside the mirror outline.  So we make a mask (with 1s for valid data) and blur it
    // the same amount and this gives us the proper weighting. In the blurred mask, points far from the edge will all be set to 1 so it won't affect the weighting.
    // Points just inside the edge of the mirror will have a smaller weighting value. These points near the edge will have a value of the sum of kernel points.  Just
    // what we need to divide the points by.
    // This is "mask" in the division below.  To be clear, "mask" will have values less than 1 (greater than 0) near the edge of the mask and is the perfect amount
    // to divide into "out" to get the properly weighted final result.
    //
    // Note the 3 lines of code below can have a very complicated mask with many masked regions and it all still just works and in fact cropGaussianBlur() supports
    // the inner outline as well as part of the mask.

    cv::GaussianBlur(in,out,cv::Size(kernelSize,kernelSize),0);
    cv::GaussianBlur(mask,mask,cv::Size(kernelSize,kernelSize),0);
    out = out / mask; // corrects for the zeroed pixels that are outside the circle (were set to zero and were in the outer mask area or center area for annular wavefronts)

    //
    // now zero out points outside of mask
    //

    //
    // outer circle of mask
    //


    cx = outside.m_center.x();
    cy = outside.m_center.y();
    radius2 = (outside.m_radius-2)*(outside.m_radius-2);

    for (int x=0; x<width; x++) {
        double dx2 = (cx-x)*(cx-x);
        for (int y=0; y<height; y++) {
            double dy2 = (cy-y)*(cy-y);
            if ((dx2+dy2) > radius2) {
                out.at<double>(y,x) = 0;
            }
        }
    }

    //
    // inner circle of mask
    //

    cx = center.m_center.x();
    cy = center.m_center.y();
    radius2 = (center.m_radius+1)*(center.m_radius+1);
    if (center.m_radius > 0) {
        for (int x=0; x<width; x++) {
            double dx = (cx-x)*(cx-x);
            for (int y=0; y<height; y++) {
                double dy = (cy-y)*(cy-y);
                if ((dx+dy) <= radius2) {
                    out.at<double>(y,x) = 0;
                }
            }
        }
    }



}

// CropGaussianBlur() averages a pixel near the edge over its inside neighbours
// only.  On a surface that is steep at the edge - the Ronchi and Foucault
// simulations add tens of waves of defocus, and at the center of curvature
// the paraboloid itself - a one sided average sits further in, so the blur
// bends the last pixels (AR2634, 5% blur, 30 waves of defocus: 0.95 waves rms
// in the outer 4 px; at 10% blur 2.5 waves).  The large smooth shape does not
// need blurring at all: fit it (piston, tilt, defocus, primary and secondary
// spherical, astigmatism, coma), blur only what is left and add the shape back
// unblurred.  The change made at the edge then stays at the noise level
// (0.014 waves) whatever the defocus.
// Pixels that are exactly 0 are no data, as everywhere in DFTFringe, and are
// left out of both the fit and the blur.  With annular Zernikes
// null_unwrapped() leaves the ring between the obstruction of the wave front
// and the larger annulus at 0 (AR2634: 137 px against 47.2% = 151 px); taken
// as data it bent the fit and pulled both edges (5% blur, 30 waves of defocus:
// 8.8 waves rms next to the hole, 0.73 at the outer edge, against 0.01/0.02).
void CropGaussianBlurDetrended(const cv::Mat &in, cv::Mat &out, int kernelSize, const CircleOutline &outside, const CircleOutline &center)
{
    const int height = in.rows;
    const int width = in.cols;
    const double cx = outside.m_center.x();
    const double cy = outside.m_center.y();
    const double R = outside.m_radius > 0 ? outside.m_radius : 1.;
    const double outR2 = (outside.m_radius - 2) * (outside.m_radius - 2);
    const double icx = center.m_center.x();
    const double icy = center.m_center.y();
    const double inR2 = (center.m_radius + 1) * (center.m_radius + 1);
    const int NT = 10;

    auto basis = [&](int x, int y, double *b){
        double X = (x - cx) / R, Y = (y - cy) / R, r2 = X * X + Y * Y;
        b[0] = 1.; b[1] = X; b[2] = Y; b[3] = r2; b[4] = r2 * r2; b[5] = r2 * r2 * r2;
        b[6] = X * X - Y * Y; b[7] = 2. * X * Y; b[8] = X * r2; b[9] = Y * r2;
    };
    // same mask as CropGaussianBlur(), less the pixels without data
    cv::Mat valid = cv::Mat::zeros(height, width, CV_8U);
    for (int y = 0; y < height; ++y)
        for (int x = 0; x < width; ++x){
            if ((cx - x) * (cx - x) + (cy - y) * (cy - y) > outR2)
                continue;
            if (center.m_radius > 0 && (icx - x) * (icx - x) + (icy - y) * (icy - y) <= inR2)
                continue;
            if (in.at<double>(y, x) == 0.)
                continue;
            valid.at<uchar>(y, x) = 1;
        }

    // least squares fit of the smooth shape over the valid pixels (normal equations)
    cv::Mat A = cv::Mat::zeros(NT, NT, CV_64F), B = cv::Mat::zeros(NT, 1, CV_64F);
    double b[NT];
    int cnt = 0;
    for (int y = 0; y < height; ++y)
        for (int x = 0; x < width; ++x){
            if (!valid.at<uchar>(y, x))
                continue;
            basis(x, y, b);
            double v = in.at<double>(y, x);
            for (int i = 0; i < NT; ++i){
                B.at<double>(i) += b[i] * v;
                for (int j = 0; j < NT; ++j)
                    A.at<double>(i, j) += b[i] * b[j];
            }
            ++cnt;
        }
    cv::Mat c;
    if (cnt < 4 * NT || !cv::solve(A, B, c, cv::DECOMP_SVD)){
        CropGaussianBlur(in, out, kernelSize, outside, center);
        return;
    }

    // residual on the valid pixels, 0 elsewhere; blur it normalized by the
    // blurred mask (as CropGaussianBlur does), so only valid pixels count
    cv::Mat smooth(height, width, CV_64F), resid = cv::Mat::zeros(height, width, CV_64F);
    cv::Mat weight(height, width, CV_64F, cv::Scalar(1e-5));
    for (int y = 0; y < height; ++y)
        for (int x = 0; x < width; ++x){
            basis(x, y, b);
            double s = 0.;
            for (int i = 0; i < NT; ++i)
                s += c.at<double>(i) * b[i];
            smooth.at<double>(y, x) = s;
            if (valid.at<uchar>(y, x)){
                resid.at<double>(y, x) = in.at<double>(y, x) - s;
                weight.at<double>(y, x) = 1.;
            }
        }
    cv::GaussianBlur(resid, resid, cv::Size(kernelSize, kernelSize), 0);
    cv::GaussianBlur(weight, weight, cv::Size(kernelSize, kernelSize), 0);
    out = cv::Mat::zeros(height, width, CV_64F);
    for (int y = 0; y < height; ++y)
        for (int x = 0; x < width; ++x)
            if (valid.at<uchar>(y, x))
                out.at<double>(y, x) = smooth.at<double>(y, x) + resid.at<double>(y, x) / weight.at<double>(y, x);
}
