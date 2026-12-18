#include "escapecancel.h"
#include <QApplication>
#include <QKeyEvent>
#include <QProgressDialog>
#include <QWidget>

int EscapeCancel::s_depth = 0;
bool EscapeCancel::s_requested = false;

EscapeCancel::EscapeCancel(QObject *parent) : QObject(parent)
{
}

EscapeCancel *EscapeCancel::instance()
{
    static EscapeCancel *inst = nullptr;
    if (inst == nullptr){
        inst = new EscapeCancel(qApp);
        qApp->installEventFilter(inst);
    }
    return inst;
}

bool EscapeCancel::requested()
{
    return s_requested;
}

bool EscapeCancel::busy()
{
    return s_depth > 0;
}

EscapeCancel::Busy::Busy()
{
    instance();                    // the filter is there from the first busy process on
    if (s_depth++ == 0)
        s_requested = false;
}

EscapeCancel::Busy::~Busy()
{
    if (--s_depth == 0)
        s_requested = false;
}

bool EscapeCancel::eventFilter(QObject *obj, QEvent *event)
{
    if (s_depth > 0 &&
        (event->type() == QEvent::KeyPress || event->type() == QEvent::ShortcutOverride)){
        QKeyEvent *ke = static_cast<QKeyEvent *>(event);
        if (ke->key() == Qt::Key_Escape && ke->modifiers() == Qt::NoModifier){
            // a question or another dialog of the process on top: Escape is its own (it
            // closes it); a progress dialog stops by itself and the process stops with it;
            // a dialog that runs the process itself says so with the property "escapeCancel"
            QWidget *modal = QApplication::activeModalWidget();
            const bool progress = qobject_cast<QProgressDialog *>(modal) != nullptr;
            const bool own = modal != nullptr && modal->property("escapeCancel").toBool();
            if (modal == nullptr || progress || own){
                if (event->type() == QEvent::KeyPress && !ke->isAutoRepeat() && !s_requested){
                    s_requested = true;
                    emit escapePressed();
                }
                if (!progress){
                    event->accept();
                    return true;
                }
            }
        }
    }
    return QObject::eventFilter(obj, event);
}
