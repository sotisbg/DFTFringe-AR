#ifndef ESCAPECANCEL_H
#define ESCAPECANCEL_H

#include <QObject>

// Escape stops a long process (Abracadabra, the batch, Accuracy, loading and saving many
// wave fronts ...).  The process opens an EscapeCancel::Busy for as long as it runs and
// looks at EscapeCancel::requested() between its steps (after each interferogram, each
// wave front ...); one step that is already running (one FFT, one stand removal) ends
// first.  The application wide filter takes Escape only while something is busy; a
// message box or another dialog open on top keeps its own Escape (it closes the box).
class EscapeCancel : public QObject
{
    Q_OBJECT
public:
    static EscapeCancel *instance();
    static bool requested();
    static bool busy();

    // while one is alive, Escape stops; the outermost one clears the request at both ends
    struct Busy {
        Busy();
        ~Busy();
        Busy(const Busy &) = delete;
        Busy &operator=(const Busy &) = delete;
    };

signals:
    void escapePressed();          // the first Escape of a busy process

protected:
    bool eventFilter(QObject *obj, QEvent *event) override;

private:
    explicit EscapeCancel(QObject *parent = nullptr);
    static int s_depth;
    static bool s_requested;
};

#endif // ESCAPECANCEL_H
