/* InterSpec: an application to analyze spectral gamma radiation data.
 
 Copyright 2018 National Technology & Engineering Solutions of Sandia, LLC
 (NTESS). Under the terms of Contract DE-NA0003525 with NTESS, the U.S.
 Government retains certain rights in this software.
 For questions contact William Johnson via email at wcjohns@sandia.gov, or
 alternative emails of interspec@sandia.gov, or srb@sandia.gov.
 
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

package gov.sandia.InterSpec;

import android.app.Activity;
import android.content.res.AssetFileDescriptor;
import android.content.res.AssetManager;
import android.content.res.Configuration;
import android.os.Build;
import android.os.Bundle;

import androidx.core.graphics.Insets;
import androidx.core.view.ViewCompat;
import androidx.core.view.WindowCompat;
import androidx.core.view.WindowInsetsCompat;
import androidx.appcompat.app.AppCompatActivity;
import androidx.core.view.OnApplyWindowInsetsListener;
import androidx.core.view.WindowInsetsControllerCompat;

import android.webkit.*;
import android.net.*;
import android.content.*;
import android.util.*;
import android.view.View;
import android.graphics.Rect;
import android.graphics.drawable.ColorDrawable;
import android.view.ViewTreeObserver;
import android.os.Message;
import android.os.ParcelFileDescriptor;

import java.io.BufferedInputStream;
import java.io.OutputStream;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Scanner;
import java.util.UUID;
import java.io.FileInputStream;
import java.io.File;
import java.io.FileWriter;
import java.io.IOException;
import java.io.FileOutputStream;

import android.database.Cursor;
import android.provider.OpenableColumns;
import android.util.Base64;
import android.widget.Toast;

import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.security.SecureRandom;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.zip.ZipEntry;
import java.util.zip.ZipInputStream;


/** Native -> Java callback invoked when the C++ side has written a download
 * to a temporary file and we should now show the system Save As dialog. */
interface CallbackFromNativeInterface {
  void callback( String tempFilePath, String displayName );
}

public class InterSpec extends AppCompatActivity
{
  // The Wt server is a process-level singleton -- it binds a TCP port once and stays up for
  // the lifetime of the process, surviving Activity recreations.  Keeping httpPort static is
  // what lets onCreate run on a recreated Activity without trying to start a second server
  // (which would either fail to bind, or succeed and silently leak the old one).
  private static int sHttpPort = 0;
  private static final Object sServerLock = new Object();

  /** Name of the preference for whether the state stored by saveSessionState(...) may be loaded at the next start. */
  private static final String MAY_RESTORE_PREF = "MayRestoreState";

  private String interspecID = "";
  private View mDecorView;
  /** File upload callback for platform versions prior to Android 5.0 */
  private ValueCallback<Uri> mUploadMessage;
  /** File upload callback for Android 5.0+ */
  private ValueCallback<Uri[]> mUploadMessageMult;
  private final static int FILECHOOSER_RESULTCODE = 1;
  private final static int OPEN_FILE_CODE = 2;

  private final static int SAVE_AS_CODE = 9821341;

  // When the C++ side finishes writing a download to a temporary file it calls back via JNI;
  // we then launch the system Save As intent and stash the temp file location here until the
  // user picks a destination in onActivityResult.  Initialized to "" so .isEmpty() never NPEs.
  private String mTempFileToSave = "";
  private String mTempFileDisplayName = "";

  /** Whether the window is currently dark; see setBarAppearance(). */
  private boolean mNightMode = false;

  private ViewTreeObserver.OnGlobalLayoutListener mLayoutListener;
  private WebView webview;

  // Single-threaded background executor for file I/O that would otherwise ANR on the UI
  // thread: copying picked URIs into the app cache (potentially tens of MB), and writing
  // export bytes back out to the user-chosen save URI.  Serialized so two concurrent
  // exports don't race on the same destination fd.
  private final ExecutorService mIoExecutor = Executors.newSingleThreadExecutor();

  /** Define a class whose member functions we can call from JavaScript. */
  class CallbackFromJavaScriptInterface {
    private InterSpec activity;

    public CallbackFromJavaScriptInterface(InterSpec activity) {
      this.activity = activity;
    }

    /* Function to call when the user wants to open a spectrum file */
    @JavascriptInterface
    public void startBrowseToOpenFile(){
      Log.d("js_inter", "startBrowseToOpenFile()");
      Intent i = new Intent(Intent.ACTION_GET_CONTENT);
      i.addCategory(Intent.CATEGORY_OPENABLE);
      i.setType("*/*");
      activity.startActivityForResult( Intent.createChooser(i,"Select File"),
              OPEN_FILE_CODE );
    }

    // TODO: other places we open up files in InterSpec, define a cooresponding function here to browse for the file and open it; where it makes sense.
  }//class CallbackFromJavaScriptInterface

  public final class WtWebChromeClient extends WebChromeClient 
  {
    @Override
    public boolean onJsAlert(WebView view, String url,  String message,  JsResult result) 
    {
      Log.d("onJsAlert", message);
      return true;
    }

    //openFileChooser for Android 2.2 (API level 8) up to Android 2.3 (API level 10)
	  public void openFileChooser(ValueCallback<Uri> uploadMsg)
	  {
      mUploadMessageMult = null;
	    mUploadMessage = uploadMsg;
	    Intent i = new Intent(Intent.ACTION_GET_CONTENT);
      i.addCategory(Intent.CATEGORY_OPENABLE);
      i.setType("*/*");
      InterSpec.this.startActivityForResult(
	    Intent.createChooser(i,"File Chooser"), FILECHOOSER_RESULTCODE);
    }

	  //openFileChooser for Android 3.0 (API level 11) up to Android 4.0 (API level 15)
    public void openFileChooser(ValueCallback<Uri> uploadMsg, String acceptType)
    {
      Log.d("onShowFileChooser", "In chooser for Android 3.0 through 4.0");
      openFileChooser(uploadMsg);
    }

    //openFileChooser for Android 4.1 (API level 16) up to Android 4.3 (API level 18)
    public void openFileChooser(ValueCallback<Uri> uploadMsg, String acceptType, String capture) 
	  {
      Log.d("onShowFileChooser", "In chooser for Android 4.1 through 4.3");
      openFileChooser(uploadMsg);
    }

    //Android 4.4 - out of luck :(

    //Android 5.0 (API level 21) and above
    public boolean onShowFileChooser( WebView webView, ValueCallback<Uri[]> filePathCallback, WebChromeClient.FileChooserParams fileChooserParams )
    {
      Log.d("onShowFileChooser", "In chooser for Android >5.0");
      mUploadMessageMult = filePathCallback;
      mUploadMessage = null;
      Intent i = new Intent(Intent.ACTION_GET_CONTENT);
      i.addCategory(Intent.CATEGORY_OPENABLE);
      i.setType("*/*");
      InterSpec.this.startActivityForResult(
              Intent.createChooser(i,"File Chooser"), FILECHOOSER_RESULTCODE);

      return true;
    }

    /** Intercept target='_blank' / window.open() navigations so we can route Wt download links
     *  through the native save path.  Wt sets target='_blank' on its WLink-as-anchor downloads,
     *  which would otherwise produce a do-nothing onCreateWindow with no URL exposed.  Trick:
     *  create a throwaway WebView, attach a WebViewClient whose shouldOverrideUrlLoading captures
     *  the URL, and hand the new view back to the framework so the load actually starts.  We
     *  then route that captured URL through nativeDownloadUrl() and abort the load. */
    @Override
    public boolean onCreateWindow( WebView view, boolean isDialog, boolean isUserGesture, Message resultMsg )
    {
      Log.d("onCreateWindow", "Intercepting target=_blank navigation");

      final WebView captureView = new WebView( view.getContext() );
      captureView.setWebViewClient( new WebViewClient() {
        @Override
        public boolean shouldOverrideUrlLoading( WebView v, String url )
        {
          Log.d("onCreateWindow", "captured url=" + url);
          handlePossibleDownloadUrl( url );
          v.destroy();
          return true;
        }
      } );

      final WebView.WebViewTransport transport = (WebView.WebViewTransport) resultMsg.obj;
      transport.setWebView( captureView );
      resultMsg.sendToTarget();
      return true;
    }

    @Override
    public boolean onConsoleMessage (ConsoleMessage consoleMessage)
    {
      Log.d("onConsoleMessage", consoleMessage.message());
      return true;
    }
  }//public final class WtWebChromeClient extends WebChromeClient 


  /** Route a URL captured from the WebView (target=_blank or DownloadListener) through the
   *  native download-to-save path.  Only localhost URLs are treated as downloads; anything else
   *  is logged and ignored.  External links could be opened in the system browser in a future
   *  enhancement (compare the wxWidgets target). */
  private void handlePossibleDownloadUrl( String url )
  {
    if( url == null || url.isEmpty() )
      return;

    final Uri u;
    try {
      u = Uri.parse( url );
    } catch( Exception e ) {
      Log.w("download", "Could not parse url='" + url + "': " + e);
      return;
    }

    final String host = (u != null) ? u.getHost() : null;
    if( "127.0.0.1".equals(host) || "localhost".equals(host) )
    {
      Log.d("download", "Routing localhost url through native save: " + url);
      nativeDownloadUrl( url );
    }
    else
    {
      Log.w("download", "Ignoring non-localhost download url='" + url + "' (host='" + host + "')");
    }
  }

  /** The name to show for a file another app gave us; never null or empty. */
  public String getDisplayFileName( Uri result )
  {
    String name = null;
    try( Cursor cursor = getContentResolver().query(result, null, null, null, null, null) )
    {
      if( cursor != null && cursor.moveToFirst() )
        name = cursor.getString(cursor.getColumnIndexOrThrow(OpenableColumns.DISPLAY_NAME));
    }catch( RuntimeException e )
    {
      // The app may not give us a name (IllegalArgumentException), or no longer let us
      // access the file (SecurityException).
      Log.w("getDisplayFileName", "Could not get name of " + result, e);
    }

    if( name == null || name.isEmpty() )
      name = result.getLastPathSegment();

    return (name == null || name.isEmpty()) ? "unnamedfile" : name;
  }//public String getDisplayFileName( Uri result ) 


  /** Where files other apps give us are copied to, each into its own sub-directory. */
  private static File openedFilesDir( Context context )
  {
    return new File( context.getCacheDir(), "opened_files" );
  }


  /** Changes a display name, which is up to the app that gave it to us, to a valid name for a file. */
  private static String toFileName( String displayName )
  {
    String name = displayName.substring( displayName.lastIndexOf('/') + 1 );
    name = name.replaceAll( "\\p{Cntrl}", "_" ).trim();

    // Android allows 255 bytes; shorten from the start, to keep the extension
    while( name.getBytes(StandardCharsets.UTF_8).length > 255 )
      name = name.substring(1);

    return (name.isEmpty() || name.equals(".") || name.equals("..")) ? "unnamedfile" : name;
  }

  /** Copies a content:// URI into the app's cache directory and returns the on-disk path.
   *  IO-heavy and must be called from a worker thread (use mIoExecutor); throws on UI thread
   *  for large files.
   *  The copy has the file's display name, since InterSpec shows it, and uses it to recognize some
   *  types of files. */
  private String copyUriToTmpDir( Uri result, final String displayName )
  {
    try
    {
      Log.d("copyUriToTmpDir", "About to open ParcelFileDescriptor for " + result );
      final ParcelFileDescriptor parcelFD = getContentResolver().openFileDescriptor(result, "r");
      if( parcelFD == null )
      {
        Log.w("copyUriToTmpDir", "openFileDescriptor returned null for " + result);
        return null;
      }

      final File tmpDir = new File( openedFilesDir(this), UUID.randomUUID().toString() );
      final File outputFile = new File( tmpDir, toFileName(displayName) );
      tmpDir.mkdirs();

      try( InputStream input = new FileInputStream( parcelFD.getFileDescriptor() );
           FileOutputStream output = new FileOutputStream( outputFile ) )
      {
        final byte[] buffer = new byte[64 * 1024];
        int length;
        while( (length = input.read(buffer)) > 0 )
          output.write(buffer, 0, length);
        output.flush();
      }
      finally
      {
        parcelFD.close();
      }

      Log.d("copyUriToTmpDir", "Done copying " + result + " -> " + outputFile.getAbsolutePath() );
      return outputFile.getAbsolutePath();
    }
    catch( IOException e )
    {
      Log.w("copyUriToTmpDir", "IOException copying " + result, e);
      runOnUiThread( new Runnable() { public void run() {
        Toast.makeText(getApplicationContext(), "Error copying file into InterSpec.", Toast.LENGTH_SHORT).show();
      } } );
      return null;
    }
    catch( RuntimeException e )
    {
      // E.g., a SecurityException if we may no longer read the file, like when InterSpec is
      // re-started from the recent apps list.
      Log.w("copyUriToTmpDir", "Exception copying " + result, e);
      runOnUiThread( new Runnable() { public void run() {
        Toast.makeText(getApplicationContext(), "Error (2) copying file into InterSpec.", Toast.LENGTH_SHORT).show();
      } } );
      return null;
    }
  }

  /** Dispatches the URI copy + InterSpec open onto the IO executor.  Safe to call from the
   *  UI thread; large spectrum files (tens of MB) won't ANR. */
  public void openFileInInterSpec( final Uri result )
  {
    Log.d("openFileInInterSpec", "Got URI and interspecID='" + interspecID + "', httpPort=" + sHttpPort );

    if( result == null )
      return;

    final String scheme = (result.getScheme() != null) ? result.getScheme().toLowerCase() : "";
    if( "interspec".equals(scheme) || "raddata".equals(scheme) )
    {
      Log.d("openFileInInterSpec", "Scheme=" + scheme + ", url=" + result );
      openAppUrl( interspecID, result.toString() );
      return;
    }

    mIoExecutor.execute( new Runnable() { public void run() {
      final String pathname = copyUriToTmpDir( result, getDisplayFileName(result) );
      if( pathname == null )
        return;

      Log.d("openFileInInterSpec", "Will send to InterSpec: " + pathname);
      final int status = openFile( interspecID, pathname );
      if( status <= 0 )
        Log.w("openFileInInterSpec", "openFile failed with status=" + status + " for " + pathname);
      // InterSpec may still be using the temp file, so it is deleted the next time we start.
    } } );
  }


  /** The files, or interspec:// or raddata:// URLs, an intent asks us to open. */
  private static List<Uri> urisToOpen( Intent intent )
  {
    final List<Uri> uris = new ArrayList<>();
    final String action = intent.getAction();

    if( Intent.ACTION_VIEW.equals(action)
            || Intent.ACTION_EDIT.equals(action)
            || Intent.ACTION_PICK.equals(action)
            || Intent.ACTION_DEFAULT.equals(action)
    //|| Intent.ACTION_BROWSABLE.equals(action)
      )
    {
      uris.add( intent.getData() );
    }else if( Intent.ACTION_SEND.equals(action) )
    {
      uris.add( (Uri) intent.getParcelableExtra(Intent.EXTRA_STREAM) );
    }else if( Intent.ACTION_SEND_MULTIPLE.equals(action) && intent.getType() != null )
    {
      final ArrayList<Uri> fileUris = intent.getParcelableArrayListExtra(Intent.EXTRA_STREAM);
      if( fileUris != null )
        uris.addAll( fileUris );
    }
    // else another intent, such as being started from the home screen

    uris.removeAll( Collections.singleton(null) );
    return uris;
  }//urisToOpen(...)

  @Override
  protected void onActivityResult( int requestCode, int resultCode, Intent intent )
  {
    super.onActivityResult(requestCode, resultCode, intent);

    if( requestCode == SAVE_AS_CODE )
    {
      final String tempPath = mTempFileToSave;
      mTempFileToSave = "";
      mTempFileDisplayName = "";

      if( resultCode != Activity.RESULT_OK )
      {
        // User cancelled.  Clean up the temp file C++ wrote for them.
        if( !tempPath.isEmpty() )
        {
          final File file = new File( tempPath );
          Log.d("SAVE_AS", "User cancelled; deleted temp=" + file.delete() + " path=" + tempPath );
        }
        return;
      }

      if( tempPath.isEmpty() )
      {
        Toast.makeText( getApplicationContext(),
                        "No output file to copy to destination - sorry!",
                        Toast.LENGTH_SHORT ).show();
        return;
      }

      final Uri destUri = intent.getData();
      if( destUri == null )
      {
        Log.w("SAVE_AS", "RESULT_OK but intent.getData() was null");
        return;
      }

      // Copy temp -> user-chosen URI on the IO executor; toast back from the UI thread.
      // Large spectrum/N42 exports can be tens of MB so doing this synchronously on the UI
      // thread would ANR.
      mIoExecutor.execute( new Runnable() { public void run() {
        final Context context = getApplicationContext();
        long totalBytes = 0;
        boolean ok = false;

        try( OutputStream output = context.getContentResolver().openOutputStream(destUri);
             FileInputStream is = new FileInputStream(tempPath) )
        {
          if( output == null )
            throw new IOException("openOutputStream returned null for " + destUri);

          final byte[] buffer = new byte[64 * 1024];
          int length;
          while( (length = is.read(buffer)) > 0 )
          {
            output.write(buffer, 0, length);
            totalBytes += length;
          }
          output.flush();
          ok = true;
          Log.d("SAVE_AS", "Wrote " + totalBytes + " bytes from " + tempPath + " -> " + destUri);
        }
        catch( IOException e )
        {
          Log.w("SAVE_AS", "Failed writing " + destUri, e);
        }
        finally
        {
          final File tmp = new File(tempPath);
          if( !tmp.delete() )
            Log.w("SAVE_AS", "Failed to delete temp file " + tempPath );
        }

        final boolean success = ok;
        runOnUiThread( new Runnable() { public void run() {
          Toast.makeText( context,
                          success ? "Done writing file." : "Error writing output file.",
                          Toast.LENGTH_SHORT ).show();
        } } );
      } } );

      return;
    }//if( this is result of save as dialog )

    if( requestCode == FILECHOOSER_RESULTCODE )
    {
      // Only the web page knows what the file is for, e.g., a background or a detector response, so
      // just give it to the page.

      // The single-URI callback (pre-API 21) wants exactly one Uri.
      if( mUploadMessage != null )
      {
        final Uri result = (intent == null || resultCode != RESULT_OK) ? null : intent.getData();
        Log.d("onActivityRe", "single-upload result=" + result);
        mUploadMessage.onReceiveValue( result );
        mUploadMessage = null;
      }
      // The multi-URI callback (API 21+) accepts any number of Uris.  Multi-select picks come
      // back in intent.getClipData(); a single-file pick comes back in intent.getData().  The
      // original code only ever looked at getData(), so even when the user selected three
      // files in the system picker, only the first one made it through.
      else if( mUploadMessageMult != null )
      {
        Uri[] dataUris = null;
        if( intent != null && resultCode == RESULT_OK )
        {
          final List<Uri> uris = new ArrayList<>();
          final ClipData clip = intent.getClipData();
          if( clip != null )
          {
            for( int i = 0; i < clip.getItemCount(); i++ )
            {
              final Uri u = clip.getItemAt(i).getUri();
              if( u != null )
                uris.add(u);
            }
          }
          else if( intent.getData() != null )
          {
            uris.add( intent.getData() );
          }
          if( !uris.isEmpty() )
            dataUris = uris.toArray(new Uri[0]);
        }

        Log.d("onActivityRe", "multi-upload count=" + (dataUris == null ? 0 : dataUris.length));
        mUploadMessageMult.onReceiveValue( dataUris );
        mUploadMessageMult = null;
      }
      else
      {
        Log.w("onActivityRe", "FILECHOOSER_RESULTCODE with neither upload callback set");
      }
    }//if( requestCode == FILECHOOSER_RESULTCODE )

    if (requestCode == OPEN_FILE_CODE) {
      Log.d("onActivityRe", "Picked file based on starting from JS");

      Uri result = intent == null || resultCode != RESULT_OK ? null : intent.getData();

      openFileInInterSpec(result);
    }
  }//protected void onActivityResult(...)

  @Override
  public void onConfigurationChanged(Configuration newConfig) {
    super.onConfigurationChanged(newConfig);
    // The configChanges= attribute in AndroidManifest.xml lists everything we want to handle
    // without recreating the Activity, which would end the user's session; the WebView itself
    // responds to layout changes via the OnGlobalLayoutListener registered in onStart.  This leaves
    // changing the parts of the window that show around the WebView between light and dark.
    final boolean wasNightMode = mNightMode;
    setBarAppearance();
    if( mNightMode != wasNightMode )
    {
      getTheme().applyStyle( R.style.AppTheme, true );
      final TypedValue background = new TypedValue();
      if( getTheme().resolveAttribute( android.R.attr.colorBackground, background, true ) )
      {
        getWindow().setBackgroundDrawable( new ColorDrawable(background.data) );
        getWindow().setStatusBarColor( background.data );
      }
    }
  }


  /** Makes the icons of the system bars contrast with the window background, which shows behind the
   *  bars, and sets mNightMode. */
  private void setBarAppearance()
  {
    final int uiMode = (getResources().getConfiguration().uiMode & Configuration.UI_MODE_NIGHT_MASK);
    mNightMode = (uiMode == Configuration.UI_MODE_NIGHT_YES);

    final WindowInsetsControllerCompat barAppearance
               = WindowCompat.getInsetsController( getWindow(), getWindow().getDecorView() );
    if( barAppearance != null )
    {
      barAppearance.setAppearanceLightStatusBars( !mNightMode );
      barAppearance.setAppearanceLightNavigationBars( !mNightMode );
    }
  }

  @Override
  public void onCreate( Bundle savedInstanceState )
  {
    // super.onCreate must run before anything else so AppCompatActivity wires up properly;
    // if any conditional below threw before we called super, the framework would raise
    // SuperNotCalledException and the app would crash on every config change.
    super.onCreate(savedInstanceState);

    Log.d("onCreate", "Starting");

    final Intent intent = getIntent();
    final List<Uri> uris = urisToOpen( intent );
    Log.d("onCreate", "action: " + intent.getAction() + ", to open: " + uris );

    // SecureRandom + 128 bits of entropy: the Wt server binds to 127.0.0.1, which on Android
    // is shared between all installed apps, so any app on the device can poke at the port.
    // The original java.util.Random + nextInt(9999999) gave ~10^7 guesses and a predictable
    // time-based seed -- trivially brute-forceable.  Base64 URL-safe encoding stays inside
    // the character set Wt's session-token validator accepts.
    final SecureRandom secureRandom = new SecureRandom();
    final byte[] tokenBytes = new byte[16];
    secureRandom.nextBytes(tokenBytes);
    interspecID = "session" + Base64.encodeToString(tokenBytes,
                                                    Base64.URL_SAFE | Base64.NO_WRAP | Base64.NO_PADDING);

    addPrimarySessionToken( interspecID );

    // Re-register the JNI -> Java save-file callback on every onCreate so it captures *this*
    // Activity instance.  On Activity recreation the old anonymous class instance closes over
    // the previous (now destroyed) Activity and runOnUiThread / startActivityForResult on it
    // are no-ops or crashes.  setFileSaveCallback replaces the previous global ref C++-side.
    setFileSaveCallback( new CallbackFromNativeInterface() {
      public void callback( final String tempFilePath, final String displayName ) {
        Log.d("fileSaveCallback", "tempFilePath='" + tempFilePath + "', displayName='" + displayName + "'");

        if( tempFilePath == null || tempFilePath.isEmpty() ) {
          runOnUiThread(new Runnable() {
            public void run() {
              Toast.makeText( getApplicationContext(),
                              "Internal error: native download produced no file.",
                              Toast.LENGTH_SHORT ).show();
            }
          });
          return;
        }

        runOnUiThread(new Runnable() {
          public void run() {
            mTempFileToSave = tempFilePath;
            mTempFileDisplayName = (displayName != null) ? displayName : "download";

            Intent intent = new Intent(Intent.ACTION_CREATE_DOCUMENT);
            intent.addCategory(Intent.CATEGORY_OPENABLE);
            intent.setType("*/*");
            intent.putExtra(Intent.EXTRA_TITLE, mTempFileDisplayName);
            startActivityForResult(intent, SAVE_AS_CODE);
          }
        });
      }
    });


    // No-title / no-action-bar is set declaratively via Theme.AppCompat.DayNight.NoActionBar
    // in res/values/styles.xml (AppTheme), so no programmatic requestWindowFeature is needed.

    {
      setContentView(R.layout.main);

      // Android 15 (API 35) lays apps targeting SDK 35 out edge-to-edge, so our window spans the
      // status bar and the gesture/navigation bar.  Nothing in the web UI accounts for those, so
      // pad the content view by the system-bar and display-cutout insets to keep the WebView in
      // the safe area.  We deliberately do not consume the insets - the soft-keyboard tracking in
      // onGlobalLayout() still needs to see them.
      ViewCompat.setOnApplyWindowInsetsListener( findViewById( android.R.id.content ),
        new OnApplyWindowInsetsListener()
        {
          @Override
          public WindowInsetsCompat onApplyWindowInsets( View v, WindowInsetsCompat windowInsets )
          {
            final Insets bars = windowInsets.getInsets( WindowInsetsCompat.Type.systemBars()
                                                        | WindowInsetsCompat.Type.displayCutout() );
            v.setPadding( bars.left, bars.top, bars.right, bars.bottom );
            return windowInsets;
          }//onApplyWindowInsets(...)
        } );

      // Now that the content is inset, the window background shows behind the system bars, so the
      // bar icons need to contrast against it rather than against page content.
      setBarAppearance();

      webview = (WebView)findViewById(R.id.webview);
      WebSettings settings = webview.getSettings();
      // LOAD_DEFAULT lets the WebView cache Wt's static assets (CSS, JS, fonts), which on a
      // cold start is the difference between an instant render and a multi-second hourglass.
      // Wt versions assets with their fingerprints so cache invalidation happens naturally.
      settings.setCacheMode(WebSettings.LOAD_DEFAULT);
      // Must be true so that target='_blank' navigations (which Wt sets on its download
      // anchors) reach WebChromeClient.onCreateWindow, where we capture the URL and route it
      // through nativeDownloadUrl().  If false, the WebView silently drops them.
      settings.setSupportMultipleWindows(true);
      settings.setJavaScriptCanOpenWindowsAutomatically(true);
      settings.setJavaScriptEnabled(true);
      //settings.setLoadWithOverviewMode(true);
      //settings.setUseWideViewPort(true);
      //settings.setSupportZoom(true);
      //settings.setGeolocationEnabled(false);
      //settings.setBuiltInZoomControls(false);
      //settings.setLayoutAlgorithm(WebSettings.LayoutAlgorithm.SINGLE_COLUMN);
      //settings.setAllowFileAccess(true);  // TODO: explore being able to save files directly from the WebView - maybe this is only accesing existing files?
      settings.setDomStorageEnabled(true);
      webview.setScrollBarStyle(WebView.SCROLLBARS_OUTSIDE_OVERLAY);
      webview.setScrollbarFadingEnabled(true);
      webview.setLayerType(View.LAYER_TYPE_HARDWARE, null);
      webview.setVerticalScrollBarEnabled(false);
      webview.setHorizontalScrollBarEnabled(false);
      webview.setScrollContainer(false);

      CallbackFromJavaScriptInterface jsInterface = new CallbackFromJavaScriptInterface(this);
      webview.addJavascriptInterface(jsInterface, "interspecJava");

      webview.setWebChromeClient( new WtWebChromeClient() );
      // Belt-and-suspenders download intercept: if Wt ever serves a resource that hits the WebView's
      // download manager directly (Content-Disposition: attachment on a same-window navigation),
      // capture it here and route through the native save path.  The primary path for Wt downloads
      // is target='_blank' anchors, which arrive via WebChromeClient.onCreateWindow above.
      webview.setDownloadListener( new DownloadListener() {
        @Override
        public void onDownloadStart( String url, String userAgent, String contentDisposition,
                                     String mimetype, long contentLength )
        {
          Log.d("onDownloadStart", "url=" + url + ", length=" + contentLength
                                   + ", contentDisposition='" + contentDisposition + "'");
          handlePossibleDownloadUrl( url );
        }
      } );

      webview.setFocusable(true);
      webview.setFocusableInTouchMode(true);
      webview.requestFocus(View.FOCUS_DOWN);

      WebViewClient ourWebClient = new WebViewClient(){
        @Override
        public boolean shouldOverrideUrlLoading( WebView view, String url )
        {
          // Wt is an all-Ajax framework: legitimate page state never arrives via a top-level
          // navigation in our WebView -- only the initial webview.loadUrl() does that, and
          // shouldOverrideUrlLoading is not consulted for it.  Any other URL load here is a
          // Wt internal anchor or form submit that would replace the current page and
          // re-trigger saved-state restoration (which can fire long-running fits, etc.).
          // Returning true blocks that.  Downloads still work via onCreateWindow (target=_blank)
          // and the DownloadListener.
          Log.d("shouldOverrideUrlLoad", "blocking top-level nav to url=" + url);
          return true;
        }
      };
      webview.setWebViewClient( ourWebClient );



      // Starting the Wt server unpacks interspec-assets.zip (~6 s on a first run, or after an
      // update) and binds the HTTP port.  Doing that on the main thread produced an "Input
      // dispatching timed out" ANR on first launch, so it runs on mIoExecutor.  Everything below
      // depends on the port -- the intent handling calls into native code, and the WebView needs
      // the URL -- so it all lives in this task; only loadUrl() is posted back to the UI thread.
      // Query this on the UI thread, before we hand off to the executor.
      final int webViewVersion = webViewChromeVersion( this );
      Log.i("onCreate", "System WebView reports Chrome version " + webViewVersion);

      mIoExecutor.execute( new Runnable(){ public void run(){

      // Start the Wt server exactly once per process.  sHttpPort survives Activity recreation
      // (config change, theme switch, etc.) so we don't try to bind a new port -- which would
      // fail if the previous instance's port is still held, or worse, succeed and leak it.
      synchronized( sServerLock )
      {
        if( sHttpPort <= 0 )  // Negative if it could not be started before
        {
          Log.i("onCreate", "First-time server start");
          deleteRecursive( openedFilesDir(InterSpec.this) ); // From when we last ran
          initNative();
          setTempDir( getCacheDir().getPath() );
          sHttpPort = startWt( InterSpec.this );
        }
        else
        {
          Log.i("onCreate", "Server already running on port " + sHttpPort);
        }
      }

      // The session opens the first file (or URL) as it is created, which happens once the WebView
      // loads the page, below, and any others once it has started.
      for( int i = 0; i < uris.size(); ++i )
      {
        final Uri fileUri = uris.get(i);
        final String scheme = fileUri.getScheme();

        if( i > 0 )
        {
          openFileInInterSpec( fileUri );
        }else if( "raddata".equalsIgnoreCase(scheme) || "interspec".equalsIgnoreCase(scheme) )
        {
          int status = setInitialFileToLoad( interspecID, fileUri.toString() );
          Log.d("onCreate", "Will open URI on load; status=" + status );
        }else if( ContentResolver.SCHEME_CONTENT.equals(scheme) )
        {
          final String pathname = copyUriToTmpDir( fileUri, getDisplayFileName(fileUri) );
          if( pathname != null )
          {
            int status = setInitialFileToLoad( interspecID, pathname );
            Log.d("onCreate", "Will open file '" + pathname + "' on load; status=" + status );
          }
        }else
        {
          // handle as file uri
          int status = setInitialFileToLoad( interspecID, fileUri.getPath() );
          Log.d("onCreate", "fileUri is NOT a SCHEME_CONTENT, but a path=" + fileUri.getPath()  + "; will open with status=" + status );
        }
      }//for( loop over uris )

      Log.d("onCreate", "Will load 'http://127.0.0.1:" + sHttpPort + "/?apptoken=" + interspecID + "'");
      runOnUiThread( new Runnable(){ public void run(){
        if( isFinishing() || isDestroyed() )
          return;

        if( (webViewVersion > 0) && (webViewVersion < MIN_WEBVIEW_CHROME_VERSION) )
        {
          Log.w("onCreate", "System WebView is Chrome " + webViewVersion + ", need at least "
                            + MIN_WEBVIEW_CHROME_VERSION + " - showing upgrade notice instead.");
          webview.loadDataWithBaseURL( null, unsupportedWebViewHtml(webViewVersion),
                                       "text/html", "utf-8", null );
          return;
        }

        if( sHttpPort <= 0 )
        {
          webview.loadDataWithBaseURL( null, serverErrorHtml(sHttpPort), "text/html", "utf-8", null );
          return;
        }

        // Like for the other platforms, the stored state is not loaded if InterSpec did not get to onStop() the
        // last time, as it may have crashed because of that state.
        final SharedPreferences prefs = getPreferences( MODE_PRIVATE );
        final boolean mayRestore = prefs.getBoolean( MAY_RESTORE_PREF, true );
        prefs.edit().putBoolean( MAY_RESTORE_PREF, false ).commit();

        webview.loadUrl("http://127.0.0.1:" + sHttpPort + "/?apptoken=" + interspecID
                        + (mayRestore ? "" : "&restore=no") );
      }} );

      }} );  // mIoExecutor.execute( ... ) -- deferred server start

      // WebView.setWebContentsDebuggingEnabled(true);
    }

    Log.d("onCreate", "done starting server ish");

    mDecorView = getWindow().getDecorView();

    final View mActivityRootView = findViewById(android.R.id.content);

    mLayoutListener = new ViewTreeObserver.OnGlobalLayoutListener() {

      /// Position of the focused <input>, in device pixels relative to the top of the WebView,
      /// fetched asynchronously via JavaScript.  We need a layout pass between getting these and
      /// applying the translation, so they are stashed here and used on the next onGlobalLayout().
      /// Negative means "not yet known" / "no input focused".
      private double mInputTopFromJS = -1.0;
      private double mInputBottomFromJS = -1.0;

      private boolean mShowingKeyboard = false;

      /// The soft keyboard covers the bottom of the WebView, and we do not want to resize the
      /// WebView (that would re-layout the whole Wt app), so instead we slide the WebView up just
      /// far enough to keep the focused input visible.
      @Override
      public void onGlobalLayout() {
        final Rect r = new Rect();
        mActivityRootView.getWindowVisibleDisplayFrame(r);

        if( !isSoftKeyboardShowing(mActivityRootView, r) )
        {
          // Keyboard is hidden: undo any slide, and forget the input position so that the next
          // time the keyboard appears we re-query it rather than reusing a stale value.
          webview.setTranslationY( 0 );
          mInputTopFromJS = mInputBottomFromJS = -1.0;
          mShowingKeyboard = false;
          return;
        }

        mShowingKeyboard = true;

        if( mInputBottomFromJS >= 0.0 )
        {
          // We are here because the JS callback below stashed a position and asked for a layout.

          // Where the WebView *would* sit with no translation applied.
          final int[] loc = new int[2];
          webview.getLocationOnScreen( loc );
          final int webviewTop = loc[1] - (int)Math.round( webview.getTranslationY() );

          final float density = mActivityRootView.getResources().getDisplayMetrics().density;
          final int margin = (int)Math.round( 8 * density );

          // Screen coordinates of the input.  Note r.bottom is a screen coordinate too -- the
          // previous code compared against (r.bottom - r.top), a *height*, and so scrolled an
          // extra r.top pixels.
          final int inputTop = (int)Math.round( webviewTop + mInputTopFromJS );
          final int inputBottom = (int)Math.round( webviewTop + mInputBottomFromJS ) + margin;

          int delta = 0;
          if( inputBottom > r.bottom )
            delta = r.bottom - inputBottom;   // negative -> slide up

          // Never slide so far that the input goes off the top; better to leave it partly
          // covered than to push it out of the window entirely.
          if( (inputTop + delta) < r.top )
            delta = r.top - inputTop;

          webview.setTranslationY( Math.min( delta, 0 ) );
        }else
        {
          // Keyboard just appeared and we do not know where the input is; ask the page.

          // Ask JS for the active input's screen-pixel top and bottom by multiplying its CSS-pixel
          // bounding-rect by window.devicePixelRatio in the WebView itself, so we don't have to
          // guess whether to apply the system DisplayMetrics density on the Java side.  The old
          // code used TypedValue.applyDimension(COMPLEX_UNIT_DIP, ...), which only matches when
          // the WebView's devicePixelRatio equals the system density -- not true on tablets that
          // set their own viewport meta or initial scale.
          webview.evaluateJavascript(
                  "(function() { " +
                          "  const el = document.activeElement; " +
                          "  if( !el || (el.tagName != 'INPUT') ) return '-1,-1';" +
                          "  const rect = el.getBoundingClientRect(); " +
                          "  const dpr = (window.devicePixelRatio || 1); " +
                          "  return '' + (rect.top * dpr) + ',' + (rect.bottom * dpr);" +
                          "})()",
                  value -> {
                    try {
                      final String[] fields = value.replaceAll("[\"']", "").split(",");
                      final double topPx = Double.parseDouble( fields[0] );
                      final double bottomPx = Double.parseDouble( fields[1] );

                      if( (topPx < 0.0) || (bottomPx <= topPx) )
                        return;  // no input focused - leave things alone

                      mInputTopFromJS = topPx;
                      mInputBottomFromJS = bottomPx;

                      // We cant alter the layout from here, so request a layout pass, which will
                      // call onGlobalLayout() again, where we apply the translation.
                      webview.requestLayout();
                    } catch( NumberFormatException e ) {
                      Log.e("WebView", "Error parsing input position from '" + value + "'", e);
                    } catch( ArrayIndexOutOfBoundsException e ) {
                      Log.e("WebView", "Unexpected input-position result '" + value + "'", e);
                    }
                  }); //webview.evaluateJavascript(...)
        }//if( we know where the input is ) / else
      }
    };

  }//public void onCreate(Bundle savedInstanceState)


  /** Minimum Chromium major version the web UI needs.
   *
   * Set by what stops the app *starting*: SpectrumChartD3.js uses optional chaining, a parse error
   * below Chrome 80, so the script never runs and the user just sees a white page.
   *
   * Two later features are deliberately not enforced here, as they degrade rather than block:
   * flexbox `gap` (Chrome 84, ~27 of our CSS files) collapses spacing, and logical assignment
   * (??=, &&=) in the lazy-loaded zxing_reader.js (Chrome 85) breaks only QR-from-image decoding.
   *
   * WebView has been updatable through Play since Android 5.0, so in practice this only bites
   * devices without Play services, or with WebView updates disabled.
   */
  private static final int MIN_WEBVIEW_CHROME_VERSION = 80;

  /** Chromium major version of the system WebView, or -1 if it could not be determined.
   *
   * Returning -1 (rather than 0) matters: we only block on a version we positively know is too
   * old, so an unparsable user-agent lets the app start normally.
   */
  private static int webViewChromeVersion( Context context )
  {
    try
    {
      final String ua = WebSettings.getDefaultUserAgent( context );
      final int idx = (ua != null) ? ua.indexOf("Chrome/") : -1;
      if( idx < 0 )
        return -1;

      int end = idx + 7;
      while( (end < ua.length()) && Character.isDigit(ua.charAt(end)) )
        end += 1;

      if( end == (idx + 7) )
        return -1;

      return Integer.parseInt( ua.substring(idx + 7, end) );
    }catch( Exception e )
    {
      Log.w("webViewChromeVersion", "Could not determine system WebView version", e);
    }

    return -1;
  }//webViewChromeVersion(...)


  /** Stand-in page shown when the system WebView is too old to parse our JavaScript.
   *
   * Deliberately plain HTML/ASCII: the apps normal localization lives in the web UI, which is
   * exactly what cannot load here.
   */
  private static String unsupportedWebViewHtml( int version )
  {
    return "<html><head><meta name='viewport' content='width=device-width, initial-scale=1'></head>"
         + "<body style='font-family:sans-serif;margin:2em;line-height:1.5;color:#222'>"
         + "<h2>InterSpec cannot start</h2>"
         + "<p>This device&#39;s <b>Android System WebView</b> is version " + version
         + ", but InterSpec needs version " + MIN_WEBVIEW_CHROME_VERSION + " or newer.</p>"
         + "<p>Please update <b>Android System WebView</b> from the Google Play Store, then "
         + "restart InterSpec.</p>"
         + "</body></html>";
  }//unsupportedWebViewHtml(...)


  /** Stand-in page shown when the server could not be started; `error` is what startWt() gave. */
  private static String serverErrorHtml( int error )
  {
    return "<html><head><meta name='viewport' content='width=device-width, initial-scale=1'></head>"
         + "<body style='font-family:sans-serif;margin:2em;line-height:1.5;color:#222'>"
         + "<h2>InterSpec could not start</h2>"
         + "<p>" + startErrorMessage(error) + " (Error code: " + error + ")</p>"
         + "<p>Please close InterSpec, and start it again.</p>"
         + "</body></html>";
  }//serverErrorHtml(...)


  /** Whether the soft keyboard is currently covering part of the window.
   *
   * On API 30+ the IME is a first-class WindowInset, so we just ask.  Below that we fall back to
   * comparing the visible frame against the window, but we have to discount the system bars: when
   * the app is laid out edge-to-edge (which Android 15 forces on apps targeting SDK 35), the
   * window spans the status and navigation bars while the visible frame does not, so the two
   * differ by ~200px with no keyboard at all.  The old `heightDiff > 100` test read that as a
   * permanently-showing keyboard, which meant the "keyboard hidden" reset never ran and a stale
   * input position was reused for whatever field was focused next.
   */
  private boolean isSoftKeyboardShowing( View rootView, Rect visibleFrame )
  {
    final WindowInsetsCompat insets = ViewCompat.getRootWindowInsets( rootView );

    if( (insets != null) && (Build.VERSION.SDK_INT >= Build.VERSION_CODES.R) )
      return insets.isVisible( WindowInsetsCompat.Type.ime() );

    int obscured = rootView.getHeight() - (visibleFrame.bottom - visibleFrame.top);
    if( insets != null )
    {
      final Insets bars = insets.getInsets( WindowInsetsCompat.Type.systemBars() );
      obscured -= (bars.top + bars.bottom);
    }

    // Use dp, not raw pixels: 100px is ~38dp here, but ~100dp on an mdpi device.  No real IME is
    // under ~120dp tall.
    final float density = rootView.getResources().getDisplayMetrics().density;
    return (obscured > (int)Math.round( 120 * density ));
  }//isSoftKeyboardShowing(...)

  @Override
  protected void onStart() {
    super.onStart();
    mDecorView.getViewTreeObserver().addOnGlobalLayoutListener(mLayoutListener);
  }

  @Override
  protected void onStop() {
    super.onStop();
    mDecorView.getViewTreeObserver().removeOnGlobalLayoutListener(mLayoutListener);

    // From here on Android can end the app without telling us, so store what the user is working on.
    // The session goes on, as we also get here when, e.g., choosing a file to open.
    if( sHttpPort > 0 )
    {
      saveSessionState( interspecID );
      getPreferences( MODE_PRIVATE ).edit().putBoolean( MAY_RESTORE_PREF, true ).apply();
    }
  }

  @Override
  protected void onPause()
  {
    super.onPause();
    Log.d("onPause", "onPause was called");
  }//void onPause()


  @Override
  protected void onResume()
  {
    super.onResume();

    Log.d("onResume", "onResume was called");
  }//void onResume()


  @Override
  protected void onNewIntent( Intent intent )
  {
    Log.d("onNewIntent", "onNewIntent" );

    //This function is called when InterSpec is already running (but in the background)
    //  and another app like Google Drive requests it to open up a file.	  
	super.onNewIntent( intent );
    setIntent( intent );

    for( final Uri uri : urisToOpen( intent ) )
      openFileInInterSpec( uri );
  }//void onNewIntent (Intent intent)
  

  @Override
  protected void onDestroy()
  {
    // Tell the Wt server to drop our session token; otherwise an Activity recreation would
    // register a new token without ever releasing the old one (a server-side leak that adds
    // up over many config changes in a long-running session).
    if( interspecID != null && !interspecID.isEmpty() )
    {
      try {
        removeSessionToken( interspecID );
      } catch( Throwable t ) {
        Log.w("onDestroy", "removeSessionToken failed for " + interspecID, t);
      }
    }
    super.onDestroy();
  }
  
  /*
  @Override
  public void onWindowFocusChanged( boolean hasFocus )
  {
    super.onWindowFocusChanged( hasFocus );

    mHideHandler.removeMessages(0);
    if( hasFocus )
    {
      mHideHandler.sendEmptyMessageDelayed(0, 300);
    }
  }//public void onWindowFocusChanged(boolean hasFocus) 
  */

  /*
  private void hideSystemUI() 
  {
    mDecorView.setSystemUiVisibility(
                  View.SYSTEM_UI_FLAG_LAYOUT_HIDE_NAVIGATION
                  | View.SYSTEM_UI_FLAG_LAYOUT_FULLSCREEN
                  | View.SYSTEM_UI_FLAG_HIDE_NAVIGATION
                  | View.SYSTEM_UI_FLAG_FULLSCREEN
                  | View.SYSTEM_UI_FLAG_LOW_PROFILE
                  | View.SYSTEM_UI_FLAG_IMMERSIVE_STICKY);

	//View.SYSTEM_UI_FLAG_IMMERSIVE View.SYSTEM_UI_FLAG_IMMERSIVE_STICKY
  }//private void hideSystemUI() 
*/

  /*
  private final Handler mHideHandler = new Handler()
  {
    @Override
    public void handleMessage(Message msg) 
	{
      hideSystemUI();
    }
  };
  */

	  
  
/*  
  public void onSaveInstanceState(Bundle savedInstanceState) 
  {
    super.onSaveInstanceState(savedInstanceState);
    
    savedInstanceState.putInt("httpPort", httpPort);
    
//    savedInstanceState.putBoolean("MyBoolean", true);
//    savedInstanceState.putDouble("myDouble", 1.9);
//    savedInstanceState.putInt("MyInt", 1);
//    savedInstanceState.putString("MyString", "Welcome back to Android");
  }
  
  @Override
  public void onRestoreInstanceState(Bundle savedInstanceState) 
  {
    super.onRestoreInstanceState(savedInstanceState);
    
    if( !savedInstanceState.containsKey("httpPort") )
    {
      return;
    }
    
//    boolean myBoolean = savedInstanceState.getBoolean("MyBoolean");
//    httpPort = savedInstanceState.getInt("httpPort");
//    String myString = savedInstanceState.getString("MyString");
  }
*/

  static
  {
    // Load the 'native-lib' library on application startup.
    System.loadLibrary("InterSpecAppLib" );
  }

  public static int startWt( Activity activity )
  {
    Log.d("WtAndroid::startWt", "in startWt ...");

    String wtAssetsDir = activity.getFilesDir().getAbsolutePath() + "/wt-assets/";
    try
    {
      copyWtAssets(wtAssetsDir, activity.getAssets());
    } catch (IOException e)
    {
      Log.d("startWt", "Caught exception extracting interspec-assets.zip, stacktrace:" );
      e.printStackTrace();
    }

    // getExternalFilesDir(null) returns null when external storage is not mounted (no SD card,
    // emulated storage unavailable, or media ejected) -- the fall back to getFilesDir() below was
    // always intended, but only tested for an empty string, so we NPE'd before reaching it.
    final File externalFilesDir = activity.getExternalFilesDir(null);
    String userDataDir = (externalFilesDir != null) ? externalFilesDir.getAbsolutePath() : "";
    if( userDataDir.isEmpty() )
      userDataDir = activity.getFilesDir().getAbsolutePath();

    String xml_config_path = wtAssetsDir + "/data/config/wt_config_mobile.xml";

    // TODO: need to change wt_error_log.log to go into cache directory

    Log.d("WtAndroid::startWt", "About to call into native");
    int httpPort = startServingInterSpec( "InterSpec", userDataDir, wtAssetsDir, xml_config_path );

    if( httpPort <= 0 )
    {
      Log.d("WtAndroid::startWt", "Failed to  " + httpPort);
      return httpPort;  // onCreate shows serverErrorHtml(...)
    }

    Log.d("WtAndroid::startWt", "Started wt application on http-port " + httpPort);

    return httpPort;
  }//public static int startWt(...)


  private static void copyWtAssets(String wtAssetsDir, AssetManager am) throws IOException, SecurityException
  {
    //We need to know if the assets have been updated since we last ran things to see if we need to
    // re-extract things (takes ~6 seconds to extract).  So as a hack for doing this, we will see
    // if interspect-assets.zip has changed size since last time, and only extract it if it has.
    // I know this isnt quite right, but close enough for now.

    final File parent_dir = new File(wtAssetsDir);
    final File sizeMarker = new File(wtAssetsDir + "/asset_size.txt");

    // Bundled-asset size is obtained from the AssetFileDescriptor in O(1) when the zip is
    // stored uncompressed in the APK (see noCompress 'zip' in app/build.gradle).  Older builds
    // had it compressed -- openFd then throws -- so fall back to a stream-and-skip pass that
    // still beats the original code's "open the zip twice and count" by 2x.
    long bundledZipLen = -1;
    try( AssetFileDescriptor afd = am.openFd("interspec-assets.zip") )
    {
      bundledZipLen = afd.getLength();
    }
    catch( IOException e )
    {
      Log.d("copyWtAssets", "openFd failed (zip is APK-compressed); falling back to stream size");
      try( InputStream desc = am.open("interspec-assets.zip", AssetManager.ACCESS_RANDOM) )
      {
        long total = 0, n;
        while( (n = desc.skip(1024L * 1024 * 1024)) > 0 )
          total += n;
        bundledZipLen = total;
      }
    }
    Log.d("copyWtAssets", "interspec-assets.zip is " + bundledZipLen + " bytes");

    // Decide whether to extract: only if assets don't exist yet, or the bundled size differs
    // from the previously-recorded size.
    boolean needToExtract = !parent_dir.exists() || !sizeMarker.exists();
    if( !needToExtract )
    {
      try( Scanner reader = new Scanner(sizeMarker) )
      {
        final long prev = reader.nextLong();
        needToExtract = (prev != bundledZipLen);
        Log.d("copyWtAssets", "previous zip size=" + prev + ", current=" + bundledZipLen
                            + ", needToExtract=" + needToExtract);
      }
      catch( Exception e )
      {
        Log.w("copyWtAssets", "Could not read previous asset size, will re-extract", e);
        needToExtract = true;
      }
    }

    if( !needToExtract )
    {
      Log.d("copyWtAssets", "No need to extract; " + wtAssetsDir + " already current");
      return;
    }

    Log.d("copyWtAssets", "Extracting interspec-assets.zip into " + wtAssetsDir);

    // Recursive-delete the existing assets so files removed in a new version of the zip don't
    // linger.  The old code called File.delete() on the four top-level subdirs, which returns
    // false silently for non-empty dirs -- meaning the cleanup never happened in practice.
    if( parent_dir.exists() )
      deleteRecursive(parent_dir);
    parent_dir.mkdirs();

    final String parent_canonical = parent_dir.getCanonicalPath();
    final String parent_prefix = parent_canonical + File.separator;

    try( BufferedInputStream bis = new BufferedInputStream(am.open("interspec-assets.zip"));
         ZipInputStream zis = new ZipInputStream(bis) )
    {
      final byte[] buffer = new byte[64 * 1024];
      ZipEntry ze;
      while( (ze = zis.getNextEntry()) != null )
      {
        final File file = new File(parent_dir, ze.getName());
        // Zip-slip guard: ensure the resolved path stays under parent_canonical, comparing
        // against (parent_canonical + File.separator) so that a sibling like "wt-assets2" can't
        // satisfy startsWith("wt-assets") and escape.
        final String canonicalPath = file.getCanonicalPath();
        if( !canonicalPath.equals(parent_canonical) && !canonicalPath.startsWith(parent_prefix) )
          throw new SecurityException("Zip path traversal blocked: '" + canonicalPath
                                      + "' is outside '" + parent_canonical + "'");

        if( ze.isDirectory() )
        {
          file.mkdirs();
        }
        else
        {
          final File p = file.getParentFile();
          if( p != null ) p.mkdirs();
          try( FileOutputStream fos = new FileOutputStream(file) )
          {
            int count;
            while( (count = zis.read(buffer)) != -1 )
              fos.write(buffer, 0, count);
          }
        }
      }
    }

    Log.d("copyWtAssets", "Extraction complete");

    try( FileWriter wr = new FileWriter(sizeMarker) )
    {
      wr.write(Long.toString(bundledZipLen));
    }
    Log.d("copyWtAssets", "Wrote asset_size.txt");
  }

  /** Recursively deletes a file or directory and all its contents.  Returns true if everything
   *  was removed successfully.  Java 7 / API 21 compatible (no Files.walkFileTree). */
  private static boolean deleteRecursive( File f )
  {
    if( f.isDirectory() )
    {
      final File[] children = f.listFiles();
      if( children != null )
      {
        for( File child : children )
          deleteRecursive(child);
      }
    }
    return f.delete();
  }


  public static native void initNative();
  public static native int startServingInterSpec( String process_name, String userdatadir, String basedir, String xml_config_path );
  /** Why startServingInterSpec(...) returned `error`, for showing to the user. */
  public static native String startErrorMessage( int error );
  public static native int openFile( String sessionToken, String filepath);
  public static native boolean openAppUrl( String sessionToken, String url );
  public static native boolean killServer();
  public static native boolean setTempDir( String tmpdir );
  /** Java side previously declared this as (String require) while the JNI implementation took
   *  jboolean; calling it would have passed a jstring pointer where a jboolean was expected
   *  (undefined behavior).  Fixed signature: boolean in -> boolean out. */
  public static native boolean setRequireSessionToken( boolean require );
  public static native boolean addPrimarySessionToken( String token );
  public static native boolean addExternalSessionToken( String token );
  public static native int removeSessionToken( String token );
  /** Has the session store its state, if the user has that option on; returns before this is done. */
  public static native void saveSessionState( String token );
  public static native int setInitialFileToLoad( String token, String filepath );
  /** Routes a Wt-served download URL through InterSpecServer::download_to_native_save, which
   *  fetches the response in-process via Wt::Http::Client and pipes the bytes back through
   *  the native file-save handler registered in startServingInterSpec.  That handler in turn
   *  calls our CallbackFromNativeInterface, which launches the ACTION_CREATE_DOCUMENT save dialog. */
  public static native void nativeDownloadUrl( String url );
  static native void setFileSaveCallback(CallbackFromNativeInterface cb);
}