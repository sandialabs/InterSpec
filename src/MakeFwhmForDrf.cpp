/* InterSpec: an application to analyze spectral gamma radiation data.
 
 Copyright 2018 National Technology & Engineering Solutions of Sandia, LLC
 (NTESS). Under the terms of Contract DE-NA0003525 with NTESS, the U.S.
 Government retains certain rights in this software.
 For questions contact William Johnson via email at wcjohns@sandia.gov, or
 alternative emails of interspec@sandia.gov.
 
 This library is free software; you can redistribute it and/or
 modify it under the terms of the GNU Lesser General Public
 License as published by the Free Software Foundation; either
 version 2.1 of the License, or (at your option) any later version.
 
 This library is distributed in the hope that it will be useful,
 but WITHOUT ANY WARRANTY; without even the implied warranty of
 MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 Lesser General Public License for more details.
 
 You should have received a copy of the GNU Lesser General Public
 License along with this library; if not, write to the Free Software
 Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA
 */

#include "InterSpec_config.h"

#include <vector>
#include <algorithm>

#include <Wt/WText.h>
#include <Wt/WLabel.h>
#include <Wt/WServer.h>
#include <Wt/WCheckBox.h>
#include <Wt/WComboBox.h>
#include <Wt/WIOService.h>
#include <Wt/WGridLayout.h>
#include <Wt/WPushButton.h>
#include <Wt/WApplication.h>
#include <Wt/WEnvironment.h>
#include <Wt/WAbstractItemModel.h>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFit.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/AuxWindow.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/GroupBox.h"
#include "InterSpec/HelpSystem.h"
#include "InterSpec/MakeDrfFit.h"
#include "InterSpec/MakeDrfChart.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/WarningWidget.h"
#include "InterSpec/MakeFwhmForDrf.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/NativeFloatSpinBox.h"
#include "InterSpec/RowStretchTreeView.h"


using namespace std;
using namespace Wt;


class FwhmPeaksModel : public  Wt::WAbstractItemModel
{
public:
  enum class Column : int { Energy, Fwhm, FWhmUncert, UserOrAuto, UseForFit, NumColumn };
  
protected:
  Column m_sort_col;
  SortOrder m_sort_order = SortOrder::Ascending;
  std::vector<MakeFwhmForDrf::TableRow> m_rows;
  const bool m_narrow;  //abbreviate the column headers - see #headerData
  
  
public:
  FwhmPeaksModel( const bool narrow )
  : Wt::WAbstractItemModel(),
  m_sort_col( Column::Energy ),
  m_narrow( narrow )
  {
  }
  
  virtual ~FwhmPeaksModel() override {}
  
  const std::vector<MakeFwhmForDrf::TableRow> &rowData() const
  {
    return m_rows;
  };
  
  
  void setRowData( const std::vector<MakeFwhmForDrf::TableRow> &data )
  {
    if( !m_rows.empty() )
    {
      beginRemoveRows( WModelIndex(), 0, static_cast<int>(m_rows.size()-1) );
      m_rows.clear();
      endRemoveRows();
    }
    
    if( !data.empty() )
    {
      beginInsertRows( WModelIndex(), 0, static_cast<int>(data.size())-1 );
      
      m_rows = data;
      sortImp( m_sort_col, m_sort_order, m_rows );
      
      endInsertRows();
    }//if( !data.empty() )
  }//void setRowData( const std::vector<MakeFwhmForDrf::TableRow> &data )
  
  
  virtual WModelIndex index( int row, int column,
                                const Wt::WModelIndex &parent = Wt::WModelIndex() ) const override
  {
    if( parent.isValid()
       || (column < 0) || (column >= static_cast<int>(Column::NumColumn))
       || (row < 0) || (row >= static_cast<int>(m_rows.size())) )
      return WModelIndex();
    
    return createIndex( row, column, nullptr );
  }
  
  
  virtual WModelIndex parent( const Wt::WModelIndex &index ) const override
  {
    return WModelIndex();
  }
  
  
  virtual int rowCount( const Wt::WModelIndex & parent = Wt::WModelIndex() ) const override
  {
    return parent.isValid() ? 0 : static_cast<int>(m_rows.size());
  }
  
  
  virtual int columnCount( const Wt::WModelIndex & parent = Wt::WModelIndex() ) const override
  {
    return parent.isValid() ? 0 : static_cast<int>(Column::NumColumn);
  }
  
  
  virtual WFlags<ItemFlag> flags( const WModelIndex &index ) const override
  {
    if( index.column() == static_cast<int>(Column::UseForFit) )
      return WFlags<ItemFlag>(ItemFlag::UserCheckable);
    
    return Wt::WFlags<ItemFlag>{};
  }
  
  virtual Wt::cpp17::any headerData( int section, Orientation orientation = Orientation::Horizontal, ItemDataRole role = ItemDataRole::Display ) const override
  {
    if( (orientation != Orientation::Horizontal) || (role != ItemDataRole::Display) )
      return Wt::cpp17::any();
    
    switch( Column(section) )
    {
      case Column::Energy:
        return m_narrow ? WString::tr("Energy") : WString::tr("Energy (keV)");
      case Column::Fwhm:
        return WString::tr("FWHM");
      case Column::FWhmUncert:
        return m_narrow ? WString::tr("fpm-fwhm-uncert-narrow") : WString::tr("fpm-fwhm-uncert");
      case Column::UserOrAuto:
        return m_narrow ? WString::tr("fpm-peak-source-narrow") : WString::tr("fpm-peak-source");
      case Column::UseForFit:
        return WString::tr("Use");
      case Column::NumColumn:
        break;
    }
    assert( 0 );
    return Wt::cpp17::any();
  }//headerData(...)

  
  virtual Wt::cpp17::any data( const Wt::WModelIndex &index, Wt::ItemDataRole role = Wt::ItemDataRole::Display ) const override
  {
    if( !index.isValid()
       || (index.column() < 0) || (index.column() >= static_cast<int>(Column::NumColumn))
       || (index.row() < 0) || (index.row() >= static_cast<int>(m_rows.size())) )
    {
      return Wt::cpp17::any();
    }
    
    if( (Column(index.column()) == Column::UseForFit) && (role != ItemDataRole::Checked) )
      return Wt::cpp17::any();

    if( (Column(index.column()) != Column::UseForFit) && (role != ItemDataRole::Display) )
      return Wt::cpp17::any();
    
    // Could implement a Wt::ItemDataRole::ToolTipRole
    
    const MakeFwhmForDrf::TableRow &row = m_rows[index.row()];
    
    char buffer[32] = { '\0' };
    switch( Column(index.column()) )
    {
      case Column::Energy:
        snprintf( buffer, sizeof(buffer), "%.2f", row.m_peak->mean() );
        break;
        
      case Column::Fwhm:
        snprintf( buffer, sizeof(buffer), "%.2f", row.m_peak->fwhm() );
        break;
      
      case Column::FWhmUncert:
        snprintf( buffer, sizeof(buffer), "%.2f", 2.35482*row.m_peak->uncertainty(PeakDef::CoefficientType::Sigma) );
        break;
        
      case Column::UserOrAuto:
        return WString::tr( row.m_is_user_peak ? "fpm-user" : "fpm-auto-fit" );
        break;
        
      case Column::UseForFit:
        return Wt::cpp17::any(row.m_use_for_fit);
        
      case Column::NumColumn:
        assert( 0 );
        break;
    }//switch( Column(index.column()) )
    
    return Wt::cpp17::any( WString(buffer) );
  }//data(...)
  
  
  void set_use( const shared_ptr<const PeakDef> &p, const bool use_peak )
  {
    for( size_t i = 0; i < m_rows.size(); ++i )
    {
      if( m_rows[i].m_peak == p )
      {
        if( m_rows[i].m_use_for_fit != use_peak )
        {
          const WModelIndex index = createIndex(static_cast<int>(i),
                                                static_cast<int>(Column::UseForFit), nullptr );
          m_rows[i].m_use_for_fit = use_peak;
          dataChanged().emit( index, index );
        }
        
        return;
      }//if( m_rows[i].m_peak == p )
    }//for( size_t i = 0; i < m_rows.size(); ++i )
    
    assert( 0 );
  }//void set_use( distances[index].second, const bool use_peak )
  
  
  virtual bool setData( const WModelIndex &index, const Wt::cpp17::any &value, ItemDataRole role = ItemDataRole::Edit ) override
  {
    if( index.parent().isValid() || (index.row() < 0)
       || (index.row() >= static_cast<int>(m_rows.size()))
       || (index.column() != static_cast<int>(Column::UseForFit))
       || !Wt::cpp17::any_has_value(value)
       || (value.type() != typeid(bool)) )
    {
      assert( 0 );
      return false;
    }
    
    m_rows[index.row()].m_use_for_fit = Wt::cpp17::any_cast<bool>(value);
    dataChanged().emit( index, index );
    
    return true;
  }//bool setData( const WModelIndex &index, const Wt::cpp17::any &value, int role = EditRole )
  
  
  static void sortImp( const Column column, const SortOrder order,
                      vector<MakeFwhmForDrf::TableRow> &rows )
  {
    const bool littleToBig = (order == SortOrder::Ascending);
    
    std::sort( begin(rows), end(rows),
              [column, littleToBig]( const MakeFwhmForDrf::TableRow &lhs,
                                    const MakeFwhmForDrf::TableRow &rhs ) -> bool {
      switch( Column(column) )
      {
        case Column::Energy:
          return littleToBig ? lhs.m_peak->mean() < rhs.m_peak->mean() : lhs.m_peak->mean() > rhs.m_peak->mean();
          
        case Column::Fwhm:
          return littleToBig ? lhs.m_peak->fwhm() < rhs.m_peak->fwhm() : lhs.m_peak->fwhm() > rhs.m_peak->fwhm();
        
        case Column::FWhmUncert:
        {
          const double l = lhs.m_peak->uncertainty(PeakDef::CoefficientType::Sigma);
          const double r = rhs.m_peak->uncertainty(PeakDef::CoefficientType::Sigma);
          return littleToBig ? l < r : l > r;
        }
          
        case Column::UserOrAuto:
          return littleToBig ? lhs.m_is_user_peak < rhs.m_is_user_peak : lhs.m_is_user_peak > rhs.m_is_user_peak;
          
        case Column::UseForFit:
          return littleToBig ? lhs.m_use_for_fit < rhs.m_use_for_fit : lhs.m_use_for_fit > rhs.m_use_for_fit;
          
        case Column::NumColumn:
          assert( 0 );
          break;
      }//switch( Column(index.column()) )
      
      return false;
    } );
  }//void sortImp( Column column, SortOrder order )
  
  
  virtual void sort( int column, SortOrder order = SortOrder::Ascending ) override
  {
    layoutAboutToBeChanged().emit();
    
    switch( Column(column) )
    {
      case Column::Energy:     case Column::Fwhm:
      case Column::FWhmUncert: case Column::UserOrAuto:
      case Column::UseForFit:
        break;
        
      case Column::NumColumn:
      default:
        throw runtime_error( "FwhmPeaksModel: invalid sort order" );
    }//switch( Column(column) )
    
    m_sort_order = order;
    m_sort_col = Column(column);
    
    sortImp( m_sort_col, m_sort_order, m_rows );
    
    layoutChanged().emit();
  }//sort(...)
  
  
  void set_peaks( const vector<shared_ptr<const PeakDef>> &user_peaks,
                 const vector<shared_ptr<const PeakDef>> &auto_fit_peaks )
  {
    if( !m_rows.empty() )
    {
      beginRemoveRows( WModelIndex(), 0, static_cast<int>(m_rows.size()-1) );
      m_rows.clear();
      endRemoveRows();
    }
    
    if( user_peaks.empty() && auto_fit_peaks.empty() )
      return;
    
    beginInsertRows( WModelIndex(), 0, static_cast<int>(user_peaks.size() + auto_fit_peaks.size())-1 );
    
    for( const auto &p : user_peaks )
    {
      MakeFwhmForDrf::TableRow r;
      r.m_is_user_peak = true;
      r.m_use_for_fit = p->useForDrfFwhmFit();
      r.m_peak = p;
      m_rows.push_back( std::move(r) );
    }//for( const auto &p : user_peaks )
    
    for( const auto &p : auto_fit_peaks )
    {
      MakeFwhmForDrf::TableRow r;
      r.m_is_user_peak = false;
      r.m_use_for_fit = p->useForDrfFwhmFit();
      r.m_peak = p;
      m_rows.push_back( std::move(r) );
    }//for( const auto &p : user_peaks )
    
    sortImp( m_sort_col, m_sort_order, m_rows );
    
    endInsertRows();
  }//void setPeaks(...)
  
  
  static vector<shared_ptr<const PeakDef>> peaks_for_use( const vector<MakeFwhmForDrf::TableRow> &rows )
  {
    vector<shared_ptr<const PeakDef>> answer;
    for( const auto &row : rows )
    {
      if( row.m_use_for_fit )
        answer.push_back( row.m_peak );
    }
    
    return answer;
  }//vector<shared_ptr<const PeakDef>> peaks_to_use() const
  
  
  vector<shared_ptr<const PeakDef>> peaks_to_use() const
  {
    return peaks_for_use( m_rows );
  }//vector<shared_ptr<const PeakDef>> peaks_to_use() const
};//class FwhmPeaksModel
 

MakeFwhmForDrfWindow::MakeFwhmForDrfWindow( const bool use_auto_fit_peaks_too )
 : AuxWindow( WString::tr("window-title-add-fwhm"),
             (AuxWindowProperties::TabletNotFullScreen
              | AuxWindowProperties::SetCloseable
              | AuxWindowProperties::DisableCollapse
              | AuxWindowProperties::EnableResize
              | AuxWindowProperties::IsModal) ),
  m_tool( nullptr )
{
  InterSpec *viewer = InterSpec::instance();
  assert( viewer );
  if( !viewer )
    return;
  
  viewer->useMessageResourceBundle( "MakeFwhmForDrf" );
  
  AuxWindow *window = this;
  
  const int ww = viewer->renderedWidth();
  const int wh = viewer->renderedHeight();
  if( ww > 100 && wh > 100 )
  {
    const int width = std::min( (8*ww)/9, 750 );
    const int height = std::min( 700, ((wh < 420) ? wh : (19*wh)/20 ) );
    
    window->resizeWindow( width, height );
    window->setMinimumSize( std::min(width,640), std::min(height,480) );
  }//if( ww > 100 && wh > 100 )
  
  shared_ptr<SpecMeas> foreground = viewer->measurment(SpecUtils::SpectrumType::Foreground );
  shared_ptr<DetectorPeakResponse> drf = foreground ? foreground->detector() : nullptr;
  
  {
    // This window gives the table nearly its full width, so only actually-narrow displays need the
    //  abbreviated columns.
    const bool narrow_layout = ((ww > 100) && (ww < 600));
    const MakeFwhmForDrf::InitialFit initial_fit = use_auto_fit_peaks_too
                                       ? MakeFwhmForDrf::InitialFit::SearchAndFit
                                       : MakeFwhmForDrf::InitialFit::FitUserPeaks;
    auto toolOwner = std::make_unique<MakeFwhmForDrf>( initial_fit, viewer, drf, narrow_layout );
    m_tool = toolOwner.get();
    window->stretcher()->addWidget( std::move(toolOwner), 0, 0 );
  }
  window->stretcher()->setContentsMargins( 0, 0, 0, 0 );
  
  AuxWindow::addHelpInFooter( window->footer(), "add-fwhm-to-drf" );
    
  WPushButton *closeButton = window->addCloseButtonToFooter( WString::tr("Cancel") );
  closeButton->clicked().connect( window, &AuxWindow::hide );
    
  WPushButton *saveAs = window->footer()->addNew<WPushButton>( WString::tr("mffdw-use-fwhm-btn") );
  WidgetUtils::applyButtonRole( saveAs, WidgetUtils::ButtonRole::Affirm );
  saveAs->clicked().connect( m_tool, &MakeFwhmForDrf::setToDrf );
  m_tool->validationChanged().connect( saveAs, [saveAs]( bool valid ){ saveAs->setEnabled( valid ); } );
  // Maybe
  //m_tool->validationChanged().connect( std::bind([m_tool,saveAs](){
  //  saveAs->setEnabled( m_tool->isValidFwhm() );
  //}) );
  
  saveAs->disable();
  window->show();
    
  window->resizeToFitOnScreen();
  window->centerWindow();
  window->rejectWhenEscapePressed( false );
}//MakeFwhmForDrfWindow constructor

  
MakeFwhmForDrf *MakeFwhmForDrfWindow::tool()
{
  return m_tool;
}
  

MakeFwhmForDrf::MakeFwhmForDrf( const InitialFit initial_fit,
                               InterSpec *viewer,
               std::shared_ptr<DetectorPeakResponse> drf,
                               const bool narrow_layout )
 : WContainerWidget(),
  m_interspec( viewer ),
  m_initial_fit( initial_fit ),
  m_owner_handles_undo_redo( false ),
  m_currently_searching( false ),
  m_auto_search_started( false ),
  m_widget_deleted( make_shared<std::atomic<bool>>(false) ),
  m_refit_scheduled( false ),
  m_undo_redo_scheduled( false ),
  m_orig_drf( drf ),
  m_user_peaks{},
  m_auto_fit_peaks{},
  m_chart( nullptr ),
  m_fwhmEqnType( nullptr ),
  m_sqrtEqnOrder( nullptr ),
  m_fitCb( nullptr ),
  m_originalBtn( nullptr ),
  m_original_form_index( DetectorPeakResponse::kNumResolutionFnctForm ),
  m_original_sqrt_order( -1 ),
  m_original_parameters{},
  m_parEdits{},
  m_error( nullptr ),
  m_equation( nullptr ),
  m_table( nullptr ),
  m_model( nullptr ),
  m_validationChanged(),
  m_updatedDrf()
{
  wApp->useStyleSheet( "InterSpec_resources/MakeFwhmForDrf.css" );
  
  addStyleClass( "MakeFwhmForDrf" );
  
  // `narrow_layout` is about how much room the *table* gets (it is on even in the wide
  //  "Modify Detector Response" dialog); this is about how much the *display* has.  On a phone
  //  there is no room for the options and the peak table side-by-side, so they stack, and the
  //  chart gives up some height to pay for it.
  int screen_width = m_interspec ? m_interspec->renderedWidth() : 0;
  if( (screen_width < 100) && m_interspec && m_interspec->isMobile() )
    screen_width = wApp->environment().screenWidth();  //not rendered yet - best guess
  const bool stack_options = ((screen_width > 100) && (screen_width < 600));
  if( stack_options )
    addStyleClass( "MakeFwhmForDrfNarrow" );
  
  m_interspec->useMessageResourceBundle( "MakeFwhmForDrf" );
    
  // Using a Wt layout since the chart requires this
  WGridLayout *layout = setLayout( std::make_unique<WGridLayout>() );
  layout->setContentsMargins( 0, 0, 0, 0 );

  // TODO: make chart be full energy range of spectrum
  //       Maybe have a parameter be "fixed"...
  // Wt4_TODO: MakeDrfChart/DrfChartHolder not yet fully migrated (DrfChartHolder uses addWidget(raw ptr))
  {
    auto chartOwned = std::make_unique<MakeDrfChart>();
    m_chart = chartOwned.get();
    m_chart->showEfficiencyPoints( false );
    DrfChartHolder *chartholder = layout->addWidget( std::make_unique<DrfChartHolder>( std::move(chartOwned) ), layout->rowCount(), 0 );
    chartholder->setHeight( stack_options ? 165 : 250 );
  }
  //layout->setRowResizable( 0, true, WLength(250, WLength::Unit::Pixel) );
  //layout->setRowStretch( 1, 1 );

  {
    auto w = std::make_unique<WText>( WString::fromUTF8(""), Wt::TextFormat::XHTML );
    m_error = w.get();
    m_error->setInline( false );
    m_error->addStyleClass( "ErrTxt" );
    m_error->hide();
    layout->addWidget( std::move(w), 1, 0 );
  }

  {
    auto w = std::make_unique<WText>( WString::fromUTF8(""), Wt::TextFormat::XHTML );
    m_equation = w.get();
    m_equation->setInline( false );
    m_equation->addStyleClass( "EqnTxt" );
    m_equation->hide();
    layout->addWidget( std::move(w), 2, 0 );
  }

  WContainerWidget *lowerDiv = layout->addWidget( std::make_unique<WContainerWidget>(), 3, 0 );
  layout->setRowStretch( 3, 1 );

  WGridLayout *lowerLayout = lowerDiv->setLayout( std::make_unique<WGridLayout>() );
  //lowerLayout->setVerticalSpacing( 0 );
  //lowerLayout->setHorizontalSpacing( 0 );
  lowerLayout->setContentsMargins( 0, 0, 0, 0 );

  WContainerWidget *optionsDiv = lowerLayout->addWidget( std::make_unique<WContainerWidget>(), 0, 0 );
  optionsDiv->addStyleClass( "Options" );

  {
    auto b = std::make_unique<GroupBox>( WString::tr("mffd-eqn-type-label") );
    GroupBox *box = b.get();
    box->addStyleClass( "OptDiv" );
    m_fwhmEqnType = box->addNew<WComboBox>();
    optionsDiv->addWidget( std::move(b) );
  }

  for( auto fcnfrm = DetectorPeakResponse::ResolutionFnctForm(0);
      fcnfrm != DetectorPeakResponse::ResolutionFnctForm::kNumResolutionFnctForm;
      fcnfrm = DetectorPeakResponse::ResolutionFnctForm( static_cast<int>(fcnfrm) + 1 ) )
  {
    switch( fcnfrm )
    {
      case DetectorPeakResponse::kGadrasResolutionFcn:
        m_fwhmEqnType->addItem( "GADRAS" );
        break;
          
      case DetectorPeakResponse::kSqrtPolynomial:
        m_fwhmEqnType->addItem( "sqrt(A0 + A1*E + ...)" );
        break;
          
      case DetectorPeakResponse::kSqrtEnergyPlusInverse:
        m_fwhmEqnType->addItem( "sqrt(A0 + A1*E + A2/E)" );
        break;
        
      case DetectorPeakResponse::kConstantPlusSqrtEnergy:
        m_fwhmEqnType->addItem( "A0 + A1*sqrt(E)" );
        break;
          
      case DetectorPeakResponse::kNumResolutionFnctForm:
        break;
    }//switch( fcnfrm )
  }//for( loop over functional forms )

  // "None" - the DRF has (or should have) no FWHM at all.  Appended last, so the combo index still
  //  equals the `ResolutionFnctForm` value, with `kNumResolutionFnctForm` meaning "none".
  m_fwhmEqnType->addItem( WString::tr("mffd-eqn-none") );

  m_fwhmEqnType->setCurrentIndex( DetectorPeakResponse::kSqrtPolynomial );
  m_fwhmEqnType->activated().connect( this, &MakeFwhmForDrf::handleFwhmEqnTypeChange );
  
  {
    auto b = std::make_unique<GroupBox>( WString::tr("mffd-num-terms-label") );
    GroupBox *box = b.get();
    box->addStyleClass( "OptDiv" );
    m_sqrtEqnOrder = box->addNew<WComboBox>();
    m_sqrtEqnOrder->addItem( "1" );
    m_sqrtEqnOrder->addItem( "2" );
    m_sqrtEqnOrder->addItem( "3" );
    m_sqrtEqnOrder->addItem( "4" );
    m_sqrtEqnOrder->addItem( "5" );
    m_sqrtEqnOrder->setCurrentIndex( 1 );
    m_sqrtEqnOrder->activated().connect( this, &MakeFwhmForDrf::handleSqrtEqnOrderChange );
    optionsDiv->addWidget( std::move(b) );
  }

  
  {
    auto paramsDivOwner = std::make_unique<GroupBox>( WString::tr("mffd-par-vals-label") );
    GroupBox *parametersDiv = paramsDivOwner.get();
    //WContainerWidget *parametersDiv = new WContainerWidget();
    parametersDiv->addStyleClass( "Parameters" );

    for( int i = 0; i < m_sqrtEqnOrder->count(); ++i )
    {
      WContainerWidget *parDiv = parametersDiv->addNew<WContainerWidget>();
      parDiv->addStyleClass( "ParDiv" );
      WLabel *label = parDiv->addNew<WLabel>( "A" + std::to_string(i) );
      label->setInline( false );
      NativeFloatSpinBox *sb = parDiv->addNew<NativeFloatSpinBox>();
      label->setBuddy( sb );
      sb->setText( "" );
      sb->setSpinnerHidden( true );
      sb->setWidth( 75 );
      sb->valueChanged().connect( this, [this, i](){ coefficientManuallyChanged(i); } );
      sb->disable();
      parDiv->setHidden( (i > m_sqrtEqnOrder->currentIndex()) );
      m_parEdits.push_back( sb );
    }//for( int i = 0; i < m_sqrtEqnOrder->count(); ++i )

    // In `ShowExisting` mode the tool opens on the DRFs own FWHM; fitting the spectrum replaces
    //  what the user already had, so it is opt-in - and reversible, through "Original FWHM".
    //  Below the coefficients, since that is what these two act on.
    if( m_initial_fit == InitialFit::ShowExisting )
    {
      WContainerWidget *fitRow = parametersDiv->addNew<WContainerWidget>();
      fitRow->addStyleClass( "FitFwhmRow" );

      m_fitCb = fitRow->addNew<WCheckBox>( WString::tr("mffd-fit-cb") );
      m_fitCb->changed().connect( this, &MakeFwhmForDrf::handleFitCheckChanged );
      HelpSystem::attachToolTipOn( m_fitCb, WString::tr("mffd-tt-fit-cb"), true );

      m_originalBtn = fitRow->addNew<WPushButton>( WString::tr("mffd-original-btn") );
      m_originalBtn->addStyleClass( "LinkBtn" );
      m_originalBtn->clicked().connect( this, &MakeFwhmForDrf::restoreOriginalFwhm );
      m_originalBtn->hide();
    }//if( InitialFit::ShowExisting )

    if( stack_options )
      lowerLayout->addWidget( std::move(paramsDivOwner), 0, 1, Wt::AlignmentFlag::Top );
    else
      lowerLayout->addWidget( std::move(paramsDivOwner), 1, 0, Wt::AlignmentFlag::Top );
  }
    
  {
    auto modelOwned = std::make_shared<FwhmPeaksModel>( narrow_layout );
    m_model = modelOwned.get();
    auto tableOwner = std::make_unique<RowStretchTreeView>();
    m_table = tableOwner.get();
    m_table->setRootIsDecorated( false ); //makes the tree look like a table! :)
    m_table->addStyleClass( "PeakTable" );
    if( narrow_layout )
      m_table->addStyleClass( "PeakTableNarrow" );
    if( stack_options )
      lowerLayout->addWidget( std::move(tableOwner), 1, 0, 1, 2 );  //full width, under the options
    else
      lowerLayout->addWidget( std::move(tableOwner), 0, 1, 2, 1 );  //right of the options
    m_table->setModel( modelOwned );
  }
  
  if( stack_options )
  {
    lowerLayout->setRowStretch( 1, 1 );     //the table takes what the options dont
    lowerLayout->setColumnStretch( 0, 1 );  //equation-type/terms drop-downs
    lowerLayout->setColumnStretch( 1, 1 );  //coefficient inputs
  }else
  {
    lowerLayout->setRowStretch( 1, 1 );
    lowerLayout->setColumnStretch( 1, 1 );
  }//if( stack_options ) / else
  
  if( narrow_layout )
  {
    // Wt only puts the sort handle in a header when that column is sortable, so dropping sorting is
    //  what buys back the width for the (already abbreviated) labels.  Must come after setModel(),
    //  since it walks the columns.  The rows arrive sorted by energy anyway.
    m_table->setSortingEnabled( false );
    
    m_table->setColumnWidth( static_cast<int>(FwhmPeaksModel::Column::Energy), 70 );
    m_table->setColumnWidth( static_cast<int>(FwhmPeaksModel::Column::Fwhm), 60 );
    m_table->setColumnWidth( static_cast<int>(FwhmPeaksModel::Column::FWhmUncert), 60 );
    m_table->setColumnWidth( static_cast<int>(FwhmPeaksModel::Column::UserOrAuto), 75 );
    m_table->setColumnWidth( static_cast<int>(FwhmPeaksModel::Column::UseForFit), 45 );
  }else
  {
    m_table->setColumnWidth( static_cast<int>(FwhmPeaksModel::Column::Energy), 115 );
    m_table->setColumnWidth( static_cast<int>(FwhmPeaksModel::Column::Fwhm), 85 );
    m_table->setColumnWidth( static_cast<int>(FwhmPeaksModel::Column::FWhmUncert), 125 );
    m_table->setColumnWidth( static_cast<int>(FwhmPeaksModel::Column::UserOrAuto), 105 );
    m_table->setColumnWidth( static_cast<int>(FwhmPeaksModel::Column::UseForFit), 60 );
  }//if( narrow_layout ) / else
  
    
  m_model->dataChanged().connect( this, &MakeFwhmForDrf::handleTableDataChange );
  m_model->rowsInserted().connect( this, &MakeFwhmForDrf::handleTableDataChange );
  m_model->rowsRemoved().connect( this, &MakeFwhmForDrf::handleTableDataChange );
  m_model->layoutChanged().connect( this, &MakeFwhmForDrf::handleTableDataChange );
    
  // If the DRF already has a FWHM, start from its functional form (and number of terms), so what
  //  gets fit here is directly comparable to what the user already has, rather than always
  //  offering a 2-term sqrt-polynomial.
  const bool show_existing = (m_initial_fit == InitialFit::ShowExisting);
  if( m_orig_drf && m_orig_drf->hasResolutionInfo() )
  {
    const DetectorPeakResponse::ResolutionFnctForm form = m_orig_drf->resolutionFcnType();
    const int form_index = static_cast<int>( form );

    // ...except GADRAS: it is the one form `MakeDrfFit::performResolutionFit` has no linear
    //  least-squares solution for (see `fit_using_lls` there), so it is a bound-constrained
    //  iterative fit that throws when it doesnt converge.  Not worth defaulting users into -
    //  unless we are only *displaying* the DRFs FWHM, where showing something other than what the
    //  detector actually has would be a lie.
    if( (show_existing || (form != DetectorPeakResponse::kGadrasResolutionFcn))
       && (form_index >= 0) && (form_index < m_fwhmEqnType->count()) )
      m_fwhmEqnType->setCurrentIndex( form_index );

    if( form == DetectorPeakResponse::kSqrtPolynomial )
    {
      const size_t num_coefs = m_orig_drf->resolutionFcnCoefficients().size();
      if( (num_coefs > 0) && (static_cast<int>(num_coefs) <= m_sqrtEqnOrder->count()) )
        m_sqrtEqnOrder->setCurrentIndex( static_cast<int>(num_coefs) - 1 );
    }//if( sqrt-polynomial )

    handleFwhmEqnTypeChange();  //sync which parameter edits are shown
  }else if( show_existing )
  {
    // Nothing to show: start on "None", rather than implying a 2-term sqrt-polynomial the detector
    //  does not have.
    m_fwhmEqnType->setCurrentIndex( DetectorPeakResponse::kNumResolutionFnctForm );
    handleFwhmEqnTypeChange();
  }//if( the DRF already has FWHM info ) / else if( show_existing )

  if( m_initial_fit == InitialFit::SearchAndFit )
  {
    startAutomatedPeakSearch();
  }else
  {
    const vector<shared_ptr<const PeakDef>> user_peaks = get_user_peaks();
    const auto dummy_auto_fit_peaks = make_shared<vector<shared_ptr<const PeakDef>>>();
    setPeaksFromAutoSearch( user_peaks, dummy_auto_fit_peaks );

    // `setPeaksFromAutoSearch` recorded a state that predates the first fit; keeping it would make
    //  the first `render()` register an undo/redo step for merely constructing the tool.  Let that
    //  render re-baseline instead (`doAddUndoRedoStep` bails out when there is no current state).
    m_current_state.reset();
  }//if( InitialFit::SearchAndFit ) / else

  scheduleUndoRedoStep();  //Fills in initial m_current_state

  if( show_existing )
  {
    // Remember what the DRF arrived with, so "Original FWHM" can always get back to it, then put
    //  it on screen.  A detector with no FWHM of its own has nothing to lose, so start fitting.
    m_original_form_index = m_fwhmEqnType->currentIndex();
    m_original_sqrt_order = (m_original_form_index == DetectorPeakResponse::kSqrtPolynomial)
                              ? m_sqrtEqnOrder->currentIndex() : -1;
    if( m_orig_drf && m_orig_drf->hasResolutionInfo() )
      m_original_parameters = m_orig_drf->resolutionFcnCoefficients();

    // Always start un-checked: with a FWHM to lose, fitting must be asked for; without one the
    //  equation type starts at "None", which is nothing to fit either.  Checking the box is what
    //  moves off "None" - see `handleFitCheckChanged`.
    const bool had_fwhm = !m_original_parameters.empty();
    if( m_fitCb )
      m_fitCb->setChecked( false );

    // `handleFwhmEqnTypeChange` above cleared the coefficients (they belong to whatever form was
    //  selected before); put the DRFs back, and show them.  Uncertainties are unknown - the DRF
    //  does not carry them - so the parameter tool-tips stay blank.
    m_parameters = m_original_parameters;
    m_uncertainties.clear();
    m_refit_scheduled = false;
    updateEquationDisplay();
    updateFitControls();

#if( PERFORM_DEVELOPER_CHECKS )
    // Opening this tool must never lose the FWHM the detector came in with.
    if( had_fwhm )
    {
      assert( m_fwhmEqnType->currentIndex() == static_cast<int>(m_orig_drf->resolutionFcnType()) );
      assert( m_parameters == m_orig_drf->resolutionFcnCoefficients() );
    }
#endif
  }else
  {
    scheduleRefit();
  }//if( show_existing ) / else
}//MakeFwhmForDrf( constructor )


MakeFwhmForDrf::~MakeFwhmForDrf()
{
  // Let any in-flight peak-search completion know not to touch this object; see `m_widget_deleted`.
  m_widget_deleted->store( true );
}//~MakeFwhmForDrf()


void MakeFwhmForDrf::render( Wt::WFlags<Wt::RenderFlag> flags )
{
  if( m_refit_scheduled )
    doRefitWork();
    
  if( m_undo_redo_scheduled )
    doAddUndoRedoStep();
  
  m_refit_scheduled = false;
  m_undo_redo_scheduled = false;
  
  WContainerWidget::render( flags );
}//void render( Wt::WFlags<Wt::RenderFlag> flags )


vector<shared_ptr<const PeakDef>> MakeFwhmForDrf::get_user_peaks()
{
  vector<shared_ptr<const PeakDef>> user_peaks;
  
  const std::shared_ptr<PeakModel> peakModel = m_interspec->peakModel();
  assert( peakModel );
  if( !peakModel )
    return user_peaks; //shouldnt happen
  
  const auto originalPeaks = peakModel->peakVec();
  std::shared_ptr<const deque< std::shared_ptr<const PeakDef> > > startingPeaks = peakModel->peaks();
  if( startingPeaks )
  {
    for( const shared_ptr<const PeakDef> &p : *startingPeaks )
    {
      if( p->gausPeak() )  //region peaks do not have a FWHM
        user_peaks.push_back( p );
    }
  }//if( startingPeaks )
  
  return user_peaks;
}//get_user_peaks() const


void MakeFwhmForDrf::startAutomatedPeakSearch()
{
  // May be called from the constructor, or deferred until the user actually looks at this tool
  //  (see `DrfModifyWidget`s FWHM tab) - either way, only ever search once.
  if( m_currently_searching || m_auto_search_started )
    return;

  auto dataPtr = m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  assert( dataPtr );
  if( !dataPtr )
  {
    passMessage( WString::tr("mffd-err-no-foreground"), 1 );
    return;
  }//if( !dataPtr )

  vector<shared_ptr<const PeakDef>> user_peaks = get_user_peaks();

  std::shared_ptr<SpecMeas> foreground = m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
  std::shared_ptr<const PeakFitDetPrefs> fitPrefs = foreground ? foreground->peakFitDetPrefs() : nullptr;

  //The results of the peak search will be placed into the vector pointed to by searchresults
  auto searchresults = std::make_shared< vector<std::shared_ptr<const PeakDef> > >();

  //Non-empty if the search threw; the callback then just takes us out of the searching state.
  auto search_error = std::make_shared<string>();

  // Wt4: the worker re-posts this to the session thread; this widget/dialog may be closed by then.
  //  `deleted_flag` is the "is this object still alive" answer: the destructor sets it, and both
  //  the set and this check happen on the session thread (the continuation runs under the
  //  `WApplication::UpdateLock`), so a false flag means `this` is still good.  Only the atomic - in
  //  its own shared control block - crosses the thread boundary; an `observing_ptr`/`bindSafe`
  //  would race `observable::observers_` (see `WidgetUtils.h`), and the id + `findById` pattern
  //  silently resolves to null for a widget that is alive but not currently in the widget tree,
  //  which is exactly how this tool used to hang in a lazily-loaded tab.  Same shape as
  //  `SpecFileQueryWidget`s `m_widgetDeleted`.
  const shared_ptr<std::atomic<bool>> deleted_flag = m_widget_deleted;
  MakeFwhmForDrf * const self = this;
  std::function<void(void)> callback
    = [self, deleted_flag, user_peaks, searchresults, search_error](){
        if( deleted_flag->load() )
          return;

        self->setPeaksFromAutoSearch( user_peaks, searchresults, *search_error );
      };


  Wt::WServer *server = Wt::WServer::instance();
  assert( server );
  if( !server )
    return;

  m_currently_searching = true;
  m_auto_search_started = true;

  // So the user gets "Currently searching for peaks..." rather than whatever the fit of the
  //  (probably empty) starting peaks had to say; matters when the search is started after this
  //  widget has already been rendered once - i.e. deferred until its tab was selected.
  scheduleRefit();

  const string seshid = wApp->sessionId();
  const shared_ptr<const DetectorPeakResponse> drf = m_orig_drf;

  // Grab the SpecMeas's persistent peak-search cancel token so this worker can
  //  be interrupted on widget/session teardown.  See `SpecMeas::peak_search_cancel_flag`.
  shared_ptr<SpecMeas> foreground_meas = m_interspec->measurment(SpecUtils::SpectrumType::Foreground);
  std::shared_ptr<const std::atomic<bool>> cancel_flag
    = foreground_meas ? foreground_meas->peak_search_cancel_flag() : nullptr;

  boost::asio::post( server->ioService(), std::bind( [=](){
    // The callback MUST be posted on every path out of here (see `search_error`) - if it isnt,
    //  `m_currently_searching` never gets cleared, and the tool is stuck showing the "searching"
    //  message for the rest of the session.
    try
    {
      const bool singleThread = false;
      auto existingPeaks = make_shared<deque<shared_ptr<const PeakDef>>>();
      existingPeaks->insert( end(*existingPeaks), begin(user_peaks), end(user_peaks) );

      *searchresults = ExperimentalAutomatedPeakSearch::search_for_peaks( dataPtr, drf, existingPeaks, singleThread, fitPrefs, cancel_flag );
    }catch( std::exception &e )
    {
      searchresults->clear();
      *search_error = e.what();
    }catch( ... )
    {
      searchresults->clear();
      *search_error = "unknown exception";
    }//try / catch

    Wt::WServer *server = Wt::WServer::instance();
    if( server )
      server->post( seshid, callback );
  } ) );
}//void startAutomatedPeakSearch();


void MakeFwhmForDrf::scheduleRefit()
{
  // `ShowExisting` opens on the FWHM the DRF already has; fitting the spectrum would replace
  //  exactly what the user came to look at, so nothing fits unless "Fit FWHM" is checked.  The peak
  //  search still runs (the table is useful either way); everything that would have triggered a fit
  //  just refreshes what is displayed.
  if( !fittingEnabled() )
  {
    updateEquationDisplay();
    return;
  }//if( fitting is turned off )

  m_refit_scheduled = true;
  scheduleRender();
}//void scheduleRefit()


void MakeFwhmForDrf::doRefitWork()
{
  m_parameters.clear();
  m_uncertainties.clear();

  // "None" is a valid choice, not a failed fit - there is simply nothing to fit.
  if( m_fwhmEqnType->currentIndex() == DetectorPeakResponse::kNumResolutionFnctForm )
  {
    m_error->hide();
    m_error->setText( "" );
    updateEquationDisplay();
    return;
  }//if( the "None" equation form )

  bool error_because_searching = false;

  try
  {
    vector<shared_ptr<const PeakDef>> peaks = m_model->peaks_to_use();
    
    if( m_currently_searching && peaks.empty() )
    {
      error_because_searching = true;
      throw runtime_error( "Still searching" );
    }
    
    auto peaks_deque = make_shared<deque<shared_ptr<const PeakDef>>>();
    peaks_deque->insert( end(*peaks_deque), begin(peaks), end(peaks) );
    
    int sqrtEqnOrder = -1;
    
    const int fwhm_type_int = m_fwhmEqnType->currentIndex();
    
    if( (fwhm_type_int < 0)
       || (fwhm_type_int >= DetectorPeakResponse::ResolutionFnctForm::kNumResolutionFnctForm) )
      throw runtime_error( "Invalid function type" );
    
    const auto fwhm_type = DetectorPeakResponse::ResolutionFnctForm( fwhm_type_int );

    //The sqrt-polynomial is the one form whose number of terms the user picks.
    if( fwhm_type == DetectorPeakResponse::kSqrtPolynomial )
      sqrtEqnOrder = m_sqrtEqnOrder->currentIndex() + 1;

    vector<float> result, uncerts;
    const double chi2 = MakeDrfFit::performResolutionFit( peaks_deque, fwhm_type,
                                                         sqrtEqnOrder, result, uncerts );

    m_parameters = result;
    m_uncertainties = uncerts;
  }catch( std::exception &e )
  {
    m_parameters.clear();
    m_uncertainties.clear();

    m_error->show();
    if( error_because_searching )
      m_error->setText( WString::tr("mffd-err-waiting-for-search") );
    else
      m_error->setText( WString::tr("mffd-err-fail-fit").arg(e.what()) );
  }//try / catch

  updateEquationDisplay();
}//void doRefitWork()


void MakeFwhmForDrf::updateEquationDisplay()
{
  const int fwhm_type_int = m_fwhmEqnType->currentIndex();
  const bool have_eqn = (!m_parameters.empty()
                         && (fwhm_type_int >= 0)
                         && (fwhm_type_int < DetectorPeakResponse::kNumResolutionFnctForm));

  if( !have_eqn )
  {
    m_equation->hide();
    m_equation->setText( "" );

    for( NativeFloatSpinBox *sb : m_parEdits )
    {
      sb->disable();
      sb->setText( "" );
      sb->setToolTip( "" );
    }

    m_validationChanged.emit( false );
    setEquationToChart();
    updateFitControls();
    return;
  }//if( nothing to display )

  const auto fwhm_type = DetectorPeakResponse::ResolutionFnctForm( fwhm_type_int );

  string eqn;
  switch( fwhm_type )
  {
    case DetectorPeakResponse::kGadrasResolutionFcn:
    case DetectorPeakResponse::kConstantPlusSqrtEnergy:
      eqn = "FWHM(x): ";
      break;

    case DetectorPeakResponse::kSqrtEnergyPlusInverse:
    case DetectorPeakResponse::kSqrtPolynomial:
      eqn = "FWHM(x) = sqrt( ";
      break;

    case DetectorPeakResponse::kNumResolutionFnctForm:
      assert( 0 );
      break;
  }//switch( fwhm_type )

  {
    const vector<float> &result = m_parameters;
    const vector<float> &uncerts = m_uncertainties;

    for( size_t i = 0; (i < m_parEdits.size()) && (i < result.size()); ++i )
    {
      m_parEdits[i]->setValue( result[i] );
      m_parEdits[i]->enable();
      m_parEdits[i]->setHidden( false );
      if( i < uncerts.size() )
        m_parEdits[i]->setToolTip( WString::tr("mffd-tt-par").arg(SpecUtils::printCompact(uncerts[i], 5)) );
      else
        m_parEdits[i]->setToolTip( "" );
      
      const string val_str = SpecUtils::printCompact(result[i], 6);
      
      switch( fwhm_type )
      {
        case DetectorPeakResponse::kGadrasResolutionFcn:
          eqn += (i ? ", " : "") + string("A") + std::to_string(i) + "=" + val_str;
          break;
          
        case DetectorPeakResponse::kSqrtEnergyPlusInverse:
          //sqrt(pars[0] + pars[1]*energy + pars[2]/energy);
          if( i == 0 )
            eqn += val_str;
          else if( i == 1 )
            eqn += " + " + val_str + "*x";
          else if( i == 2 )
            eqn += " + " + val_str + "/x";
          break;
          
        case DetectorPeakResponse::kConstantPlusSqrtEnergy:
          //pars[0] + pars[1]*sqrt(energy);
          if( i == 0 )
            eqn += val_str;
          else if( i == 1 )
            eqn += " + " + val_str + "*sqrt(x)";
          break;
          
        case DetectorPeakResponse::kSqrtPolynomial:
          //FWHM = sqrt( Sum_i{A_i*pow(x/1000,i)} );
          if( i == 0 )
            eqn += val_str;
          else if( i == 1 )
            eqn += " + " + val_str + "*x/1000";
          else
            eqn += " + " + val_str + "*(x/1000)^" + std::to_string(i);
          break;
          
        case DetectorPeakResponse::kNumResolutionFnctForm:
          assert( 0 );
          break;
      }//switch( fwhm_type )
    }//for( size_t i = 0; (i < m_parEdits.size()) && (i < result.size()); ++i )
    
    if( fwhm_type != DetectorPeakResponse::kGadrasResolutionFcn )
      eqn += " )";
  }

  m_error->hide();
  m_error->setText( "" );
  m_equation->show();
  m_equation->setText( eqn );

  m_validationChanged.emit( true );

  setEquationToChart();
  updateFitControls();
}//void updateEquationDisplay()


void MakeFwhmForDrf::setEquationToChart()
{
  auto meas = m_interspec->displayedHistogram(SpecUtils::SpectrumType::Foreground);
  vector<shared_ptr<const PeakDef>> peaks = m_model->peaks_to_use();
  
  const int fwhm_type_int = m_fwhmEqnType->currentIndex();
  
  if( (fwhm_type_int < 0)
     || (fwhm_type_int > DetectorPeakResponse::ResolutionFnctForm::kNumResolutionFnctForm) )
    throw runtime_error( "Invalid function type" );
  
  const auto fwhm_type = DetectorPeakResponse::ResolutionFnctForm( fwhm_type_int );
  
  MakeDrfChart::FwhmCoefType chart_fwhm_type = MakeDrfChart::FwhmCoefType::Gadras;
  switch( fwhm_type )
  {
    case DetectorPeakResponse::kGadrasResolutionFcn:
      chart_fwhm_type = MakeDrfChart::FwhmCoefType::Gadras;
      break;
    case DetectorPeakResponse::kSqrtPolynomial:
      chart_fwhm_type = MakeDrfChart::FwhmCoefType::SqrtEqn;
      break;
    case DetectorPeakResponse::kSqrtEnergyPlusInverse:
      chart_fwhm_type = MakeDrfChart::FwhmCoefType::SqrtEnergyPlusInverse;
      break;
    case DetectorPeakResponse::kConstantPlusSqrtEnergy:
      chart_fwhm_type = MakeDrfChart::FwhmCoefType::ConstantPlusSqrtEnergy;
      break;
      
    case DetectorPeakResponse::kNumResolutionFnctForm:
      //"None" - the peak data still charts, just with no equation drawn through it.
      break;
  }//switch( fwhm_type )
  
  float min_energy = -999, max_energy = -999;
  vector<MakeDrfChart::DataPoint> datapoints;
  for( const auto &peak : peaks )
  {
    MakeDrfChart::DataPoint point;
    point.energy = static_cast<float>( peak->mean() );
    point.livetime = meas ? meas->live_time() : 1.0f;
    point.peak_area = peak->peakArea();
    point.peak_area_uncertainty = 2.35482f*peak->peakAreaUncert();
    point.peak_fwhm = peak->fwhm();
    point.peak_fwhm_uncertainty = 2.35482f*peak->sigmaUncert();
    point.source_count_rate = 0;
    point.source_count_rate_uncertainty = 0;
    point.distance = 1.0*PhysicalUnits::meter;
    point.source_information = "";
    point.peak_color = peak->lineColor().isDefault() ? std::string() : peak->lineColor().cssText( true );
    point.background_peak_area = 0;
    point.background_peak_live_time = 0;
    
    min_energy = (min_energy < 0.0) ? point.energy : std::min(point.energy, min_energy);
    max_energy = (max_energy < 0.0) ? point.energy : std::max(point.energy, max_energy);
    
    datapoints.push_back( std::move(point) );
  }//for( const auto &peak : peaks )
  
  const float det_diameter = m_orig_drf ? m_orig_drf->detectorDiameter()
                                        : static_cast<float>(2.54f*PhysicalUnits::cm);
  
  m_chart->setDataPoints( datapoints, det_diameter, 0.0f, min_energy, max_energy );
  m_chart->setFwhmCoefficients( m_parameters, m_uncertainties, chart_fwhm_type, MakeDrfChart::EqnEnergyUnits::keV );
}//void setEquationToChart()


void MakeFwhmForDrf::setPeaksFromAutoSearch( vector<shared_ptr<const PeakDef>> user_peaks,
                             shared_ptr<vector<shared_ptr<const PeakDef>>> auto_search_peaks,
                             string error_msg )
{
  assert( auto_search_peaks );

  m_currently_searching = false;

  if( !error_msg.empty() )
    passMessage( WString::tr("mffd-err-search-failed").arg(error_msg),
                 WarningWidget::WarningMsgHigh );

  // `auto_search_peaks` will contain both the original users peaks, as well as the auto-fit
  //  peaks, but we want to keep them separate to indicate to the user, so we'll just remove
  //  the peaks in `auto_search_peaks` that overlap with the user peaks.  Not perfect, but
  //  good enough probably.
  vector<shared_ptr<const PeakDef>> filtered_auto_search;
  if( auto_search_peaks )
  {
    for( const auto &p : *auto_search_peaks )
    {
      bool overlaps_user = false;
      const double mean = p->mean();
      for( size_t i = 0; !overlaps_user && (i < user_peaks.size()); ++i )
        overlaps_user = (fabs(user_peaks[i]->mean() - mean) < 0.5*user_peaks[i]->fwhm());
      if( !overlaps_user )
        filtered_auto_search.push_back( p );
    }//for( const auto &p : *auto_search_peaks )
  }//if( auto_search_peaks )
  
  
  m_model->set_peaks( user_peaks, filtered_auto_search ); //should trigger a re-fit
  
  
  // If more than a handful of peaks, fit to a function, then go through and uncheck outliers
  vector<shared_ptr<const PeakDef>> initial_fit_peaks = m_model->peaks_to_use();
  if( initial_fit_peaks.size() > 9 )  //9 is arbitrary
  {
    try
    {
      auto peaks_deque = make_shared<deque<shared_ptr<const PeakDef>>>();
      peaks_deque->insert( end(*peaks_deque), begin(initial_fit_peaks), end(initial_fit_peaks) );
      
      int sqrt_eqn_order = 3;
      const auto fwhm_type = DetectorPeakResponse::ResolutionFnctForm::kSqrtPolynomial;
      
      auto meas = m_interspec->displayedHistogram(SpecUtils::SpectrumType::Foreground);
      
      vector<float> result, uncerts;
      const double chi2 = MakeDrfFit::performResolutionFit( peaks_deque, fwhm_type,
                                                            sqrt_eqn_order, result, uncerts );
      
      vector<pair<double,shared_ptr<const PeakDef>>> distances;
      for( const auto &p : initial_fit_peaks )
      {
        double pred_fwhm = 0.0;
        const double mean = 0.001 * p->mean();
        for( size_t i = 0; i < result.size(); ++i )
          pred_fwhm += result[i] * std::pow( mean, 1.0*i );
        pred_fwhm = sqrt( pred_fwhm );
        const double frac_diff = fabs( p->fwhm() - pred_fwhm ) / p->fwhm();
        if( !IsNan(frac_diff) && !IsInf(frac_diff) )
          distances.emplace_back( frac_diff, p );
      }//for( const auto &p : initial_fit_peaks )
      
      std::sort( begin(distances), end(distances),
        []( const pair<double,shared_ptr<const PeakDef>> &lhs,
            const pair<double,shared_ptr<const PeakDef>> &rhs) -> bool {
          return lhs.first > rhs.first;
        } );

      // Limit to un-selecting max of 20% of peaks (arbitrarily chosen), if the deviate
      // more than 17.5% from the fit (again, arbitrarily chosen).
      const size_t max_remove = static_cast<size_t>( std::ceil( 0.2*distances.size() ) );
      for( size_t index = 0; (index < max_remove) && (index < distances.size()); ++index )
      {
        if( distances[index].first < 0.175 ) //0.175 chosen arbitrarily
          break;
        m_model->set_use( distances[index].second, false );
      }
    }catch( std::exception & )
    {
      // Oh, well, wasnt meant to be
    }//try / catch
  }//if( a good number of peaks )
  
  
  m_current_state = currentState();

  // `FwhmPeaksModel::set_peaks` emits nothing when there were no rows and there are still none
  //  (e.g. a search that found nothing, with no user peaks), so schedule the refit ourselves -
  //  otherwise the "Currently searching for peaks..." message would stay up even though we are
  //  no longer searching.
  scheduleRefit();

  wApp->triggerUpdate();
}//setPeaksFromAutoSearch(...)


void MakeFwhmForDrf::handleTableDataChange()
{
  scheduleUndoRedoStep();
  scheduleRefit();
}//void handleTableDataChange();


void MakeFwhmForDrf::handleFwhmEqnTypeChange()
{
  size_t num_pars = 0;
  const int fwhm_index = std::max(0,m_fwhmEqnType->currentIndex());
  const auto fwhm_type = DetectorPeakResponse::ResolutionFnctForm( fwhm_index );
  bool showSqrtEqn = false;
  switch( fwhm_type )
  {
    case DetectorPeakResponse::kGadrasResolutionFcn:
      num_pars = 3;
      break;
      
    case DetectorPeakResponse::kSqrtPolynomial:
      showSqrtEqn = true;
      num_pars = static_cast<int>( std::max(0,m_sqrtEqnOrder->currentIndex()) + 1);
      break;
      
    case DetectorPeakResponse::kSqrtEnergyPlusInverse:
      num_pars = 3;
      break;
      
    case DetectorPeakResponse::kConstantPlusSqrtEnergy:
      num_pars = 2;
      break;
      
    case DetectorPeakResponse::kNumResolutionFnctForm:
      //"None" - no equation, hence no coefficients to show.
      num_pars = 0;
      break;
  }//switch( fwhm_type )
  
  // The coefficients belong to the form they came from; a different form (or term count) needs its
  //  own.  Callers either re-fit, or restore/seed the coefficients right after calling us.
  m_parameters.clear();
  m_uncertainties.clear();

  if( m_sqrtEqnOrder->parent() )
    m_sqrtEqnOrder->parent()->setHidden( !showSqrtEqn );
  
  for( size_t i = 0; i < num_pars; ++i )
  {
    if( m_parEdits[i]->parent() )
      m_parEdits[i]->parent()->show();
  }
  
  for( size_t i = num_pars; i < m_parEdits.size(); ++i )
  {
    m_parEdits[i]->setValue( 0.0f );
    
    if( m_parEdits[i]->parent() )
      m_parEdits[i]->parent()->hide();
  }
  
  scheduleUndoRedoStep();
  scheduleRefit();
}//void handleFwhmEqnTypeChange();


void MakeFwhmForDrf::restrictToConstantPlusSqrtEnergy()
{
  m_fwhmEqnType->setCurrentIndex( DetectorPeakResponse::kConstantPlusSqrtEnergy );
  m_fwhmEqnType->disable();
  if( m_fwhmEqnType->parent() )
    m_fwhmEqnType->parent()->hide();

  handleFwhmEqnTypeChange();
}//void restrictToConstantPlusSqrtEnergy()


void MakeFwhmForDrf::handleSqrtEqnOrderChange()
{
  handleFwhmEqnTypeChange();
  scheduleUndoRedoStep();
}//void handleSqrtEqnOrderChange()


void MakeFwhmForDrf::coefficientManuallyChanged( const int coef_num )
{
  assert( (coef_num >= 0) && (coef_num < static_cast<int>(m_parEdits.size())) );
  
  if( (coef_num < 0) || (coef_num >= static_cast<int>(m_parEdits.size())) )
  {
    return;
  }
  
  const float value = m_parEdits[coef_num]->value();
  assert( coef_num < m_parameters.size() );
  if( coef_num >= m_parameters.size() )
    m_parameters.resize(coef_num + 1, 0.0f );
  m_parameters[coef_num] = value;
  m_uncertainties.clear();
  
  setEquationToChart();
  scheduleUndoRedoStep();
}//void coefficientManuallyChanged( const int coef_num )


Wt::Signal<bool> &MakeFwhmForDrf::validationChanged()
{
  return m_validationChanged;
}


Wt::Signal<> &MakeFwhmForDrf::stateChanged()
{
  return m_stateChanged;
}


void MakeFwhmForDrf::setOwnerHandlesUndoRedo( const bool owner_handles )
{
  m_owner_handles_undo_redo = owner_handles;
}//void setOwnerHandlesUndoRedo( const bool )


bool MakeFwhmForDrf::fittingEnabled() const
{
  return (!m_fitCb || m_fitCb->isChecked());
}//bool fittingEnabled() const


void MakeFwhmForDrf::handleFitCheckChanged()
{
  if( m_fitCb->isChecked() )
  {
    // Fitting needs an equation to fit, and "None" is the one form that has none - move to the
    //  general-purpose default rather than leaving a checked box that cannot do anything.
    if( m_fwhmEqnType->currentIndex() == DetectorPeakResponse::kNumResolutionFnctForm )
    {
      m_fwhmEqnType->setCurrentIndex( DetectorPeakResponse::kSqrtPolynomial );
      handleFwhmEqnTypeChange();
    }

    startAutomatedPeakSearch();  //no-op if already searching, or already searched
    scheduleRefit();
  }else
  {
    // Turning fitting off keeps whatever is on screen; the user can hand-edit it, or take the
    //  detectors own FWHM back with "Original FWHM".
    updateEquationDisplay();
  }

  updateFitControls();
  scheduleUndoRedoStep();
}//void handleFitCheckChanged()


void MakeFwhmForDrf::restoreOriginalFwhm()
{
  if( (m_original_form_index >= 0) && (m_original_form_index < m_fwhmEqnType->count()) )
    m_fwhmEqnType->setCurrentIndex( m_original_form_index );

  if( (m_original_sqrt_order >= 0) && (m_original_sqrt_order < m_sqrtEqnOrder->count()) )
    m_sqrtEqnOrder->setCurrentIndex( m_original_sqrt_order );

  handleFwhmEqnTypeChange();  //shows the right coefficient edits, and clears their values

  m_parameters = m_original_parameters;
  m_uncertainties.clear();
  m_refit_scheduled = false;  //`handleFwhmEqnTypeChange` may have asked for a fit; we are restoring

  updateEquationDisplay();
  updateFitControls();
  scheduleUndoRedoStep();
}//void restoreOriginalFwhm()


void MakeFwhmForDrf::updateFitControls()
{
  if( m_fitCb )
  {
    // Only a foreground is required: checking the box with "None" selected picks an equation form
    //  to fit, rather than being unusable.
    const bool have_data = !!m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );

    m_fitCb->setEnabled( have_data );
    m_fitCb->setToolTip( have_data ? WString::tr("mffd-tt-fit-cb")
                                   : WString::tr("mffd-tt-fit-needs-foreground") );
  }//if( m_fitCb )

  if( m_originalBtn )
  {
    // Only an escape hatch: nothing to go back to while the fit is driving the equation, and
    //  nothing to go back from when it already matches the detector.
    const bool differs = (m_fwhmEqnType->currentIndex() != m_original_form_index)
                         || (m_parameters != m_original_parameters);
    m_originalBtn->setHidden( fittingEnabled() || !differs );
  }//if( m_originalBtn )
}//void updateFitControls()


bool MakeFwhmForDrf::isValidFwhm() const
{
  return !m_parameters.empty();
}//bool isValidFwhm() const


void MakeFwhmForDrf::setToDrf()
{
  assert( !m_parameters.empty() );
  if( m_parameters.empty() )
    return;
  
  // Set current FWHM to DRF and broadcast out to the rest of the app
  shared_ptr<SpecMeas> foreground = m_interspec->measurment(SpecUtils::SpectrumType::Foreground);
  shared_ptr<DetectorPeakResponse> prev_det = foreground ? foreground->detector() : nullptr;
  
  shared_ptr<DetectorPeakResponse> new_det;
  if( prev_det )
  {
    new_det = make_shared<DetectorPeakResponse>( *prev_det );
    new_det->setParentHashValue( prev_det->hashValue() );
  }else
  {
    new_det = make_shared<DetectorPeakResponse>( "Flat Response", "FWHM info only" );
    new_det->setIntrinsicEfficiencyFormula( "1.0", 2.54*PhysicalUnits::cm, PhysicalUnits::keV,
                                            0.0f, 0.0f, DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic);
  }
  
  const auto fwhm_type = DetectorPeakResponse::ResolutionFnctForm( std::max(0,m_fwhmEqnType->currentIndex()) );
  new_det->setFwhmCoefficients( m_parameters, fwhm_type );
  m_interspec->detectorChanged().emit(new_det);
  
  UndoRedoManager *undoManager = m_interspec->undoRedoManager();
  if( undoManager && undoManager->canAddUndoRedoNow() )
  {
    auto undo = [prev_det](){
      InterSpec::instance()->detectorChanged().emit(prev_det);
    };
    
    auto redo = [new_det](){
      InterSpec::instance()->detectorChanged().emit(new_det);
    };
    
    undoManager->addUndoRedoStep( undo, redo, "Change FWHM for DRF" );
  }//if( m_parent && undoManager )
  
  m_updatedDrf.emit(new_det);
}//void setToDrf()


Wt::Signal<std::shared_ptr<DetectorPeakResponse>> &MakeFwhmForDrf::updatedDrf()
{
  return m_updatedDrf;
}//Wt::Signal<> &updatedDrf()


std::shared_ptr<MakeFwhmForDrf::ToolState> MakeFwhmForDrf::currentState() const
{
  auto answer = make_shared<MakeFwhmForDrf::ToolState>();
  
  answer->m_fwhm_index = m_fwhmEqnType->currentIndex();
  answer->m_sqrt_eqn_index = m_sqrtEqnOrder->currentIndex();
  answer->m_rows = m_model->rowData();
  answer->m_parameters = m_parameters;
  answer->m_uncertainties = m_uncertainties;
  answer->m_orig_drf = m_orig_drf;
  
  return answer;
}//std::shared_ptr<ToolState> currentState() const


void MakeFwhmForDrf::setState( shared_ptr<const MakeFwhmForDrf::ToolState> state )
{
  assert( state );
  if( !state )
    return;
  
  m_current_state = state;
  
  assert( (state->m_fwhm_index >= 0) && (state->m_fwhm_index < m_fwhmEqnType->count()) );
  if( (state->m_fwhm_index >= 0) && (state->m_fwhm_index < m_fwhmEqnType->count()) )
    m_fwhmEqnType->setCurrentIndex( state->m_fwhm_index );
  
  assert( (state->m_sqrt_eqn_index >= 0) && (state->m_sqrt_eqn_index < m_sqrtEqnOrder->count()) );
  if( (state->m_sqrt_eqn_index >= 0) && (state->m_sqrt_eqn_index < m_sqrtEqnOrder->count()) )
    m_sqrtEqnOrder->setCurrentIndex( state->m_sqrt_eqn_index );
  
  handleFwhmEqnTypeChange();
  
  m_model->setRowData( state->m_rows );
  
  m_parameters = state->m_parameters;
  m_uncertainties = state->m_uncertainties;

  m_orig_drf = state->m_orig_drf;

  // In `ShowExisting` mode the coefficients are the state - re-fitting them from the spectrum would
  //  throw away exactly what the undo step is restoring.  `handleFwhmEqnTypeChange` above may have
  //  scheduled such a refit (it does once the user has asked for a fit at least once), so take it
  //  back before it can land.
  if( m_initial_fit == InitialFit::ShowExisting )
  {
    m_refit_scheduled = false;
    updateEquationDisplay();
  }else
  {
    scheduleRefit(); //It should already be scheduled, but just to be explicit
  }
}//void setState( std::shared_ptr<const ToolState> state )


void MakeFwhmForDrf::doAddUndoRedoStep()
{
  UndoRedoManager *undoManager = m_owner_handles_undo_redo ? nullptr
                                                           : m_interspec->undoRedoManager();
  if( !m_owner_handles_undo_redo && (!undoManager || !undoManager->canAddUndoRedoNow()) )
    return;

  shared_ptr<MakeFwhmForDrf::ToolState> state = currentState();
  assert( state );
  if( !state )
    return;

  // The two guards below apply whoever records the step, so they come before the owner branch: the
  //  constructor schedules one call purely to baseline `m_current_state`, and a call whose state
  //  matches that baseline is not a change at all.  Telling an owner otherwise means the mere
  //  rendering of this tool reads as a user edit - which had DrfModifyWidget flag its Monte-Carlo
  //  response stale, enable "Generate Response" and offer to regenerate, before the user had
  //  touched anything.
  if( !m_current_state )
  {
    m_current_state = state;
    return;
  }

  if( (*state) == (*m_current_state) )
    return;

  shared_ptr<const MakeFwhmForDrf::ToolState> prev_state = m_current_state;
  m_current_state = state;

  // An owner that records steps for us keeps them in ITS state, since our own steps below resolve
  //  their target through the standalone FWHM window - which, embedded, is not where we live.
  if( m_owner_handles_undo_redo )
  {
    m_stateChanged.emit();
    return;
  }//if( m_owner_handles_undo_redo )

  auto undo = [prev_state](){
    InterSpec *viewer = InterSpec::instance();
    MakeFwhmForDrfWindow *window = viewer ? viewer->fwhmFromForegroundWindow(false) : nullptr;
    if( window )
      window->tool()->setState( prev_state );
  };
    
  auto redo = [this,state](){
    InterSpec *viewer = InterSpec::instance();
    MakeFwhmForDrfWindow *window = viewer ? viewer->fwhmFromForegroundWindow(false) : nullptr;
    if( window )
      window->tool()->setState( state );
  };
    
  undoManager->addUndoRedoStep( undo, redo, "FWHM from spectrum tool change" );
}//void doAddUndoRedoStep()


void MakeFwhmForDrf::scheduleUndoRedoStep()
{
  // An owner is told about a change whether or not undo/redo is currently taking steps - it tracks
  //  its own state, and gating that on the undo manager would silently stop the owner noticing
  //  edits (e.g. while undo/redo is disabled).
  UndoRedoManager *undoManager = m_interspec->undoRedoManager();
  if( m_owner_handles_undo_redo || (undoManager && undoManager->canAddUndoRedoNow()) )
  {
    m_undo_redo_scheduled = true;
    scheduleRender();
  }
}//void scheduleUndoRedoStep()


bool MakeFwhmForDrf::ToolState::operator==( const MakeFwhmForDrf::ToolState &rhs ) const
{
  if( (m_fwhm_index != rhs.m_fwhm_index)
     || (m_sqrt_eqn_index != rhs.m_sqrt_eqn_index)
     || (m_parameters != rhs.m_parameters)
     || (m_uncertainties != rhs.m_uncertainties)
     || (m_rows.size() != rhs.m_rows.size()) )
  {
    return false;
  }
     
  vector<MakeFwhmForDrf::TableRow> lhs_row = m_rows;
  vector<MakeFwhmForDrf::TableRow> rhs_row = rhs.m_rows;
  FwhmPeaksModel::sortImp( FwhmPeaksModel::Column::Energy, Wt::SortOrder::Ascending, lhs_row );
  FwhmPeaksModel::sortImp( FwhmPeaksModel::Column::Energy, Wt::SortOrder::Ascending, rhs_row );
  
  assert( lhs_row.size() == rhs_row.size() );
  for( size_t i = 0; (i < lhs_row.size()) && (i < rhs_row.size()); ++i )
  {
    if( (lhs_row[i].m_is_user_peak != rhs_row[i].m_is_user_peak)
       || (lhs_row[i].m_use_for_fit != rhs_row[i].m_use_for_fit)
      || (lhs_row[i].m_peak != rhs_row[i].m_peak) )
    {
      return false;
    }
  }
  
  return true;
}//ToolState::operator==
