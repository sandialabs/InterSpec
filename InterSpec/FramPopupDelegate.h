#ifndef FRAMPOPUPDELEGATE_H
#define FRAMPOPUPDELEGATE_H

#include <memory>

#include <Wt/WWidget.h>
#include <Wt/WModelIndex.h>
#include <Wt/WItemDelegate.h>
#include <Wt/Core/observing_ptr.hpp>

class FRAMPopupBox;

/** Item delegate for the Spectrum File Query results column showing FRAM isotopics; hovering over
 a cell shows a FRAMPopupBox with the full FRAM results table for that row.

 The model must provide the rows FRAM results JSON for #IsotopicsJsonRole.
 */
class FRAMPopupDelegate : public Wt::WItemDelegate
{
public:
  /** Model data role that provides the FRAM isotopics JSON (as a WString) for a row. */
  static constexpr int IsotopicsJsonRole = Wt::ItemDataRole::User + 100;

  /** @param popup The popup to show on hover; must outlive (or be owned alongside) the view.
      @param hoverColumn The model column this delegate is set for.
   */
  FRAMPopupDelegate( FRAMPopupBox *popup, int hoverColumn );
  virtual ~FRAMPopupDelegate();

  virtual std::unique_ptr<Wt::WWidget> update( Wt::WWidget *widget,
                                               const Wt::WModelIndex &index,
                                               Wt::WFlags<Wt::ViewItemRenderFlag> flags ) override;

  /** Builds the HTML table shown in the popup, from the FRAM results JSON. */
  static std::string popupHtml( const std::string &isotopics_json );

private:
  Wt::Core::observing_ptr<FRAMPopupBox> m_popup;
  int m_hoverColumn;
};

#endif
