#ifndef FRAMPOPUPBOX_H
#define FRAMPOPUPBOX_H

#include <Wt/WString.h>
#include <Wt/WPopupWidget.h>

namespace Wt
{
class WText;
class WWidget;
class WContainerWidget;
}

/** A transient popup used to show the full FRAM results table when hovering over a FRAM
 isotopics cell in the Spectrum File Query results.

 This is a global (WPopupWidget) widget; the owner should keep it alive via
 `WObject::addChild(...)`.
 */
class FRAMPopupBox : public Wt::WPopupWidget
{
public:
  FRAMPopupBox();

  void showFor(Wt::WWidget *anchor, const Wt::WString& html);

private:
  Wt::WContainerWidget* m_box = nullptr;
  Wt::WText* m_text = nullptr;
};

#endif
