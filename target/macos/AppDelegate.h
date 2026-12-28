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

#import <Cocoa/Cocoa.h>
#import <WebKit/WebKit.h>

// We will override WKWebView, so we can detect file drop in obj-c
//  and grab their file path, to then inject into JS, so we can avoid
//  waiting and doing the upgrade.
@interface OurWebView : WKWebView
@end

@interface AppDelegate : NSObject <NSApplicationDelegate,WKNavigationDelegate,WKUIDelegate,WKScriptMessageHandler>
@property (nonatomic,strong) OurWebView *InterSpecWebView;
//@property (nonatomic, strong) WKWebViewConfiguration *webConfig;

@property (nonatomic) BOOL isServing;
// The files, and "interspec://..." links, to open once there is a session.
@property (strong, nonatomic) NSMutableArray<NSURL *> *urlsNeedOpening;
@property (strong, nonatomic) NSString *UrlServingOn;
@property (strong, nonatomic) NSString *UrlUniqueId;

// Session recovery tracking properties
@property (nonatomic) BOOL sessionIsValid;
@property (nonatomic, strong) NSDate *lastSessionValidation;
@property (nonatomic) NSInteger sessionRecoveryAttempts;
@property (nonatomic, strong) NSTimer *sessionHealthCheckTimer;

@property (assign) IBOutlet NSWindow *window;

-(void) terminated: (NSNotification *)notification;
-(void) application:(NSApplication *)application openURLs:(NSArray<NSURL *> *)urls;
-(BOOL) applicationShouldTerminateAfterLastWindowClosed:(NSApplication *)sender;
-(void)themeChanged:(NSNotification *) notification;

-(void)application:(NSApplication *)app didDecodeRestorableState:(NSCoder *)coder;
-(void)application:(NSApplication *)app willEncodeRestorableState:(NSCoder *)coder;
-(void)applicationWillTerminate:(NSNotification *)notification;

-(void)enableWebInspector;

-(NSString *)generateSessionToken;

// Session recovery methods
-(void)validateCurrentSession;
-(void)recoverSession;
-(void)periodicSessionHealthCheck;

// Debug simulation methods (only used when PERFORM_DEVELOPER_CHECKS is true)
-(void)simulateWebViewTermination;
-(void)simulateSessionInvalidation;
-(void)togglePeriodicHealthCheck;

@end
