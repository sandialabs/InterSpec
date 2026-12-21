#include "InterSpec/FramPopupBox.h"

#include <Wt/WText.h>
#include <Wt/WColor.h>
#include <Wt/WWidget.h>
#include <Wt/WContainerWidget.h>
#include <Wt/WCssDecorationStyle.h>

FRAMPopupBox::FRAMPopupBox()
  : Wt::WPopupWidget( std::make_unique<Wt::WContainerWidget>() )
{
  setTransient(true, 200);
  m_box = static_cast<Wt::WContainerWidget *>(implementation());
  m_box->addStyleClass("hover-popup");
  m_box->decorationStyle().setBackgroundColor(Wt::WColor("white"));
  m_box->setPadding(8);
  m_box->setAttributeValue(
    "style",
    "background-color:white;"
    "opacity:1;"
    "border:1px solid #888;"
    "border-radius:4px;"
    "box-shadow:0 2px 10px rgba(0,0,0,0.35);"
    "z-index:10000;"
  );

  m_text = m_box->addNew<Wt::WText>();
  m_text->setTextFormat( Wt::TextFormat::XHTML );
}

void FRAMPopupBox::showFor(Wt::WWidget *anchor, const Wt::WString& html)
{
  m_text->setText(html);
  setAnchorWidget(anchor, Wt::Orientation::Horizontal);
  show();
}
