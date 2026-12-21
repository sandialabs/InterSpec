#include "InterSpec/FramPopupDelegate.h"

#include <string>
#include <cstdio>
#include <stdexcept>

#include <Wt/WText.h>
#include <Wt/Utils.h>
#include <Wt/WString.h>
#include <Wt/WAbstractItemModel.h>

#include <nlohmann/json.hpp>

#include "InterSpec/FramPopupBox.h"

namespace
{
  /** The cell widget for the FRAM column: the displayed text, plus the rows FRAM results JSON,
   which is refreshed on every delegate update, so the hover popup always reflects the current row
   (e.g., after a sort or a new query), without having to re-connect signals.
   */
  class FramCell : public Wt::WText
  {
  public:
    FramCell()
      : Wt::WText()
    {
      setObjectName( "t" );
      setTextFormat( Wt::TextFormat::Plain );
    }

    std::string m_isotopics_json;
  };//class FramCell
}//namespace


FRAMPopupDelegate::FRAMPopupDelegate( FRAMPopupBox *popup, int hoverColumn )
  : Wt::WItemDelegate(),
    m_popup( popup ),
    m_hoverColumn( hoverColumn )
{
  //nothing to do
}


FRAMPopupDelegate::~FRAMPopupDelegate()
{
}


std::unique_ptr<Wt::WWidget> FRAMPopupDelegate::update( Wt::WWidget *widget,
                                                        const Wt::WModelIndex &index,
                                                        Wt::WFlags<Wt::ViewItemRenderFlag> flags )
{
  if( flags.test( Wt::ViewItemRenderFlag::Editing ) || (index.isValid() && (index.column() != m_hoverColumn)) )
    return Wt::WItemDelegate::update( widget, index, flags );

  std::unique_ptr<Wt::WWidget> newWidget;
  FramCell *cell = dynamic_cast<FramCell *>( widget );
  if( !cell )
  {
    auto cellOwner = std::make_unique<FramCell>();
    cell = cellOwner.get();
    newWidget = std::move( cellOwner );

    // Connect once, when the cell is created; the JSON is read when the mouse enters the cell.
    const Wt::Core::observing_ptr<FRAMPopupBox> popup = m_popup;
    cell->mouseWentOver().connect( cell, [cell, popup](){
      if( popup )
        popup->showFor( cell, Wt::WString::fromUTF8( FRAMPopupDelegate::popupHtml( cell->m_isotopics_json ) ) );
    } );

    cell->mouseWentOut().connect( cell, [popup](){
      if( popup )
        popup->hide();
    } );
  }//if( !cell )

  Wt::WString value;
  std::string isotopics_json;
  if( index.isValid() )
  {
    try
    {
      value = Wt::asString( index.data( Wt::ItemDataRole::Display ) );
    }catch( std::exception & )
    {
      value = "unknown";
    }

    try
    {
      isotopics_json = Wt::asString( index.data( Wt::ItemDataRole(IsotopicsJsonRole) ) ).toUTF8();
    }catch( std::exception & )
    {
      isotopics_json.clear();
    }
  }//if( index.isValid() )

  cell->setText( value );
  cell->m_isotopics_json = isotopics_json;

  cell->setStyleClass( index.isValid() ? Wt::asString( index.data( Wt::ItemDataRole::StyleClass ) ) : Wt::WString() );
  if( flags.test( Wt::ViewItemRenderFlag::Selected ) )
    cell->addStyleClass( "Wt-selected" );

  return newWidget;
}//std::unique_ptr<WWidget> update(...)


std::string FRAMPopupDelegate::popupHtml( const std::string &isotopics_json )
{
  using Wt::Utils::htmlEncode;

  std::string popupHtml =
    "<div style='min-width:250px'>"
    "<h3>FRAM Results</h3>";
  try
  {
    nlohmann::json results = nlohmann::json::parse( isotopics_json );
    const nlohmann::json* res = &results;
    if( results.is_array() )
    {
      res = nullptr;
      for( const auto &entry : results )
      {
        if( entry.is_object() && entry.contains("Isotopics") )
        {
          res = &entry;
          break;
        }
      }
    }
    if( !res || !res->is_object() || !res->contains("Isotopics") )
      throw std::runtime_error("FRAM JSON does not contain Isotopics");

    std::string parameterSet;
    if( res->contains("Header") && (*res)["Header"].is_object() )
      parameterSet = (*res)["Header"].value("parameter_set", "");

    popupHtml +=
      "<div><b>Parameter Set:</b> " + htmlEncode(parameterSet) + "</div><br/>";

    popupHtml += "<table style='border-collapse:collapse;'>";

    popupHtml +=
      "<tr>"
      "<th style='padding:4px 12px;text-align:left;'></th>";

    for( const auto &nuc : (*res)["Isotopics"] )
    {
      popupHtml +=
        "<th style='padding:4px 12px;text-align:center;'>"
        + htmlEncode( nuc.value("nuclide", std::string("")) ) +
        "</th>";
    }

    popupHtml += "</tr>";
    auto addRow = [&]( const char *label, const char *jsonKey, bool percent )
    {
      popupHtml +=
        "<tr><td style='padding:4px 12px;font-weight:bold;'>"
        + std::string(label) +
        "</td>";

      for( const auto &nuc : (*res)["Isotopics"] )
      {
        const double value = nuc.value(jsonKey, 0.0);
        char buff[64];
        snprintf(buff, sizeof(buff), "%.4f", value);
        popupHtml +=
          "<td style='padding:4px 12px;text-align:left;'>"
          + std::string(buff)
          + (percent ? "%" : "")
          + "</td>";
      }
      popupHtml += "</tr>";
    };

    addRow("Mass %",          "mass_percent",    true);
    addRow("Sigma (stat)",    "mass_sigma_stat", false);
    addRow("RSD (stat)",      "mass_rsd_stat",   true);
    addRow("Sigma (stat+sys)","mass_sigma_sys",  false);
    addRow("RSD (stat+sys)",  "mass_rsd_sys",    true);

    popupHtml += "</table>";
  }catch( const std::exception &e )
  {
    popupHtml += "<div>Failed to parse FRAM JSON: " + htmlEncode( std::string(e.what()) ) + "</div>";
  }

  popupHtml += "</div>";

  return popupHtml;
}//std::string popupHtml( const std::string &isotopics_json )
