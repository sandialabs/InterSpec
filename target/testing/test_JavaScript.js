#!/usr/bin/env node
/* Tests of some of InterSpec's JavaScript: the actual files are run, with stand-ins for the browser, or Electron.

   No dependencies - run directly (or with ctest, if CMake found Node.js):
       node target/testing/test_JavaScript.js
 */

'use strict';

const assert = require('assert');
const fs = require('fs');
const os = require('os');
const path = require('path');
const vm = require('vm');
const Module = require('module');
const EventEmitter = require('events');

const ROOT = path.join( __dirname, '..', '..' );
const read = name => fs.readFileSync( path.join(ROOT, name), 'utf8' ).replace( /\r\n/g, '\n' );
const tmpdir = fs.mkdtempSync( path.join( fs.realpathSync(os.tmpdir()), 'interspec_js_test_' ) );
const quiet = { log(){}, warn(){}, error(){}, debug(){} };

const tests = [];
const test = (name, fn) => tests.push( { name, fn } );
const later = ms => new Promise( resolve => setTimeout(resolve, ms) );


/* ---- target/electron/app/main.js ---- */

const MAIN_JS = path.join( ROOT, 'target/electron/app/main.js' );

/** Runs main.js as `InterSpec <args>`; returns what it did, and functions to act on it.  `batchCode` is what a batch analysis returns. */
function startElectron( args, haveLock, batchCode ){
  const calls = [];
  const app = new EventEmitter();
  class Exited extends Error {}
  Object.assign( app, { name: 'x', commandLine: { appendSwitch(){} }, setAsDefaultProtocolClient(){}, setName(){}, relaunch(){},
    getPath(){ return tmpdir; }, quit(){ calls.push( ['quit'] ); }, exit( code ){ calls.push( ['exit', code] ); throw new Exited(); },
    requestSingleInstanceLock(){ return haveLock; } } );

  const windows = [];
  class BrowserWindow extends EventEmitter {
    constructor(){
      super();
      windows.push( this );
      this.webContents = Object.assign( new EventEmitter(), { setWindowOpenHandler(){}, getURL: () => this.url,
              session: Object.assign( new EventEmitter(), { setProxy(){ return Promise.resolve(); } } ) } );
    }
    loadURL( url ){ this.url = url; }
    getBounds(){ return { x: 0, y: 0, width: 10, height: 10 }; }
    isMinimized(){ return false; }
    isMaximized(){ return false; }
    focus(){}
  }

  const bounds = { x: 0, y: 0, width: 1000, height: 1000 };
  const electron = { app, BrowserWindow, Menu: { setApplicationMenu(){} }, shell: {},
    dialog: { showErrorBox( title, msg ){ calls.push( ['error', msg] ); } },
    screen: { getPrimaryDisplay(){ return { bounds }; }, getAllDisplays(){ return []; } } };

  let messageToNode = null;
  const functions = {
    openFile( token, files ){
      if( (typeof token !== 'string') || (typeof files !== 'string') )
        throw new TypeError( 'openFile: Expected two strings' );
      calls.push( ['open', ...JSON.parse(files)] );
    },
    setInitialFileToLoad( token, file ){ calls.push( ['initial', file] ); },
    startServingInterSpec(){ return 1234; },
    runBatchAnalysis( argv ){ calls.push( ['batch', ...argv.slice(1)] ); return batchCode || 0; },
    setMessageToNodeJsCallback( fn ){ messageToNode = fn; }
  };
  const addon = new Proxy( functions, { get( target, key ){ return (key in target) ? target[key] : () => undefined; } } );

  const original = { load: Module._load, argv: process.argv, filename: require.main.filename, chdir: process.chdir,
                     log: console.log, platform: Object.getOwnPropertyDescriptor( process, 'platform' ) };
  const pretend = fn => {
    Module._load = function( name, ...rest ){
      return (name === 'electron') ? electron : name.endsWith( 'InterSpecAddOn.node' ) ? addon
                                              : original.load.call( this, name, ...rest );
    };
    Object.defineProperty( process, 'platform', Object.assign( {}, original.platform, { value: 'linux' } ) );
    process.argv = ['InterSpec', ...args];
    process.chdir = () => {};
    require.main.filename = MAIN_JS;
    console.log = () => {};
    try {
      fn();
    }catch( e ){
      if( !(e instanceof Exited) )
        throw e;
    }finally {
      Object.defineProperty( process, 'platform', original.platform );
      Object.assign( process, { argv: original.argv, chdir: original.chdir } );
      Object.assign( Module, { _load: original.load } );
      require.main.filename = original.filename;
      console.log = original.log;
    }
  };

  delete require.cache[MAIN_JS];
  pretend( () => require( MAIN_JS ) );

  return { calls, windows,
    opened: () => calls.filter( c => (c[0] === 'open') || (c[0] === 'initial') ).map( c => c.slice(1) ).flat(),
    ready: () => pretend( () => app.emit( 'ready' ) ),
    secondInstance: ( more_args, dir ) => pretend( () => app.emit( 'second-instance', {}, ['InterSpec', ...more_args], dir ) ),
    sessionLoaded: () => pretend( () => messageToNode( windows[0].appSessionToken, 'SessionFinishedLoading', '' ) ),
    pageLoaded: () => pretend( () => windows[0].webContents.emit( 'did-finish-load', {} ) ) };
}//startElectron

const spectra = ['a.n42', 'b.n42', 'c.n42'].map( name => path.join( tmpdir, name ) );
spectra.forEach( file => fs.writeFileSync( file, 'x' ) );

test( 'Electron: a batch analysis is run when InterSpec is already open', () => {
  const args = ['--batch-peak-fit', '--exemplar', spectra[0], spectra[1]];
  for( const haveLock of [false, true] ){
    const { calls } = startElectron( args, haveLock );
    assert.deepStrictEqual( calls.map( c => c[0] ), ['batch', 'quit'] );
    assert.deepStrictEqual( calls[0].slice( 1, 1 + args.length ), args );
  }

  // Without it, a second instance only passes its files to the first; as it does for one in a "/batch" folder
  assert.deepStrictEqual( startElectron( [spectra[0]], false ).calls, [['quit'], ['exit', -1]] );
  assert.deepStrictEqual( startElectron( ['/batch/a.n42'], false ).calls, [['quit'], ['exit', -1]] );
} );

// Electron ends with a code of 0 after `app.quit()`, whatever `process.exitCode` is; only `app.exit( code )` gives another one
test( 'Electron: a batch analysis that fails ends with its exit code', () => {
  const args = ['--batch-peak-fit', '--exemplar', path.join( tmpdir, 'missing.n42' ), spectra[1]];
  const last_call = code => startElectron( args, true, code ).calls.pop();
  assert.ok( [['quit'], ['exit', 0]].some( call => call.join() === last_call( 0 ).join() ) );
  assert.deepStrictEqual( last_call( 1 ), ['exit', 1] );
  assert.deepStrictEqual( last_call( -7 ), ['exit', -7] );  //the "data" folder was not found
} );

test( 'Electron: files opened while the first window is still loading are not lost', async () => {
  for( const session_first of [false, true] ){
    const main = startElectron( [spectra[0]], true );
    main.ready();
    main.secondInstance( ['b.n42'], tmpdir );  //before the window has its session token
    await later( 20 );
    assert.ok( main.windows[0].appSessionToken );
    main.secondInstance( [spectra[2]], os.homedir() );  //before there is a session
    assert.deepStrictEqual( main.opened(), [] );

    (session_first ? main.sessionLoaded : main.pageLoaded)();
    (session_first ? main.pageLoaded : main.sessionLoaded)();
    assert.deepStrictEqual( main.opened(), spectra );

    main.secondInstance( [spectra[1]], tmpdir );
    assert.deepStrictEqual( main.opened(), [...spectra, spectra[1]] );
    assert.strictEqual( main.windows.length, 1 );
  }
} );

test( 'Electron: files given through a symbolic link are opened', async () => {
  const link = path.join( tmpdir, 'latest.n42' );
  try{
    fs.symlinkSync( spectra[0], link );
  }catch( e ){
    return;  //Windows only lets some users make them
  }

  const main = startElectron( [link], true );
  main.ready();
  await later( 20 );
  assert.deepStrictEqual( main.opened(), [link] );
  main.pageLoaded();
  main.sessionLoaded();
  main.secondInstance( ['latest.n42'], tmpdir );
  assert.deepStrictEqual( main.opened(), [link, link] );

  main.secondInstance( [tmpdir], tmpdir );  //a folder is not a file to open
  assert.deepStrictEqual( main.opened(), [link, link] );
} );


/* ---- The sandboxes of the LLM's run_javascript tool ---- */

/** Runs `code` with LlmJsSandbox.js, with each iframe and worker being its own context. */
function runInBrowserSandbox( code, data, timeoutMs ){
  return new Promise( resolve => {
    const listeners = {};
    let iframe = null, num_workers = 0;
    const page = { console: quiet, setTimeout, clearTimeout, Wt: { emit: (id, name, json) => resolve( Object.assign( JSON.parse(json), { num_workers } ) ) } };
    page.window = page;
    page.addEventListener = (type, fn) => { listeners[type] = fn; };

    page.document = { getElementById: () => null, body: { appendChild( element ){
      const frame = { console: quiet, listeners: {}, JSON };
      frame.window = frame;
      frame.addEventListener = (type, fn) => { frame.listeners[type] = fn; };
      frame.parent = { postMessage: message => setImmediate( () => {
        listeners.message( { data: message, source: element.contentWindow } );
      } ) };
      frame.Blob = class { constructor( parts ){ this.text = parts.join(''); } };
      frame.URL = { createObjectURL: blob => blob.text };
      frame.Worker = class {
        constructor( text ){
          num_workers += 1;
          const scope = { listeners: {}, console: quiet };
          scope.self = scope;
          scope.addEventListener = (type, fn) => { scope.listeners[type] = fn; };
          scope.postMessage = message => setImmediate( () => { if( !this.ended ) this.onmessage( { data: message } ); } );
          this.scope = vm.createContext( scope );
          vm.runInContext( text, this.scope, { filename: 'blob:null/1' } );  //as call stacks have it in a browser
        }
        // An endless loop goes on in another thread; here it is stopped, and gives no answer
        postMessage( message ){
          this.scope.event = { data: message };
          try{ vm.runInContext( 'listeners.message( event )', this.scope, { timeout: 200 } ); }catch( e ){ this.ended = true; }
        }
        terminate(){ this.ended = true; }
      };
      vm.createContext( frame );
      element.contentWindow = { postMessage: message => setImmediate( () => { frame.listeners.message( { data: message } ); } ) };
      vm.runInContext( element.srcdoc.match( /<script>([^]*)<\/script>/ )[1], frame );
      setImmediate( element.onload );
    } } };
    page.document.createElement = () => iframe = { style: {}, isConnected: true,
      setAttribute( name, value ){ this[name] = value; }, addEventListener( type, fn ){ this['on' + type] = fn; } };

    vm.createContext( page );
    vm.runInContext( read( 'InterSpec_resources/LlmJsSandbox.js' ), page );
    page.InterSpec.LlmJsSandbox.init( 'bridge' );
    page.InterSpec.LlmJsSandbox.run( 'r1', code, data, timeoutMs );
  } );
}//runInBrowserSandbox

const sandbox_expressions = [
  ['2 + 2', 4], ['2 + 2;', 4], ['data.a*2;\n', 42], ['Math.max(3,4) // biggest', 4], ['data.a*2; // it is twice\n', 42],
  ['"a; // b"', 'a; // b'], ['({b: data.a})', {b: 21}], ['const x = 3;\nreturn x*data.a;', 63], ['const x = 3;', null],
  ["data.a*2; // it's twice", 42], ['2+2; // a "quoted" `note`', 4], ['2 + 2; /* four */', 4], ['data.a; // a\r\n// b; c\n', 21],
  ['"a; // b"; // it\'s', 'a; // b'], ['["a;", "/*;"].join("//;");', 'a;//;/*;'], ['3; /* a */ data.b = 1; /* b */', null],
  ['return 4; // it\'s "four"', 4], ['const y = 1; ' + '/'.repeat(200) + '\nreturn y;', 1]
];

test( 'LlmJsSandbox.js: gives the value of an expression, also when it ends in a semicolon or comment', async () => {
  for( const [code, expected] of sandbox_expressions ){
    const answer = await runInBrowserSandbox( code, { a: 21 }, 5000 );
    assert.strictEqual( answer.errorMessage, null, code );
    assert.deepStrictEqual( JSON.parse( answer.resultJson ), expected, code );
  }
} );

test( 'LlmJsSandbox.js: an error has its message, also when the browser leaves it out of the call stack', async () => {
  const error_of = async code => (await runInBrowserSandbox( code, null, 5000 )).errorMessage;

  // Chrome starts the call stack with the error, so it should not be there twice
  assert.strictEqual( (await error_of( 'throw new TypeError("the reason")' )).split( 'TypeError: the reason' ).length, 2 );
  assert.strictEqual( await error_of( 'throw "the reason"' ), 'the reason' );

  // The call stacks of Safari (so the macOS and iOS apps), and of Firefox
  for( const stack of ['anonymous@\\n@blob:null/1:47:18', 'anonymous@blob:null/1 line 47 > Function:3:7\\n@blob:null/1:47:18\\n'] ){
    const message = await error_of( `const e = new TypeError( "the reason" ); e.stack = "${stack}"; throw e;` );
    assert.match( message, /TypeError: the reason/ );
  }

  // Where it is; Safari only gives this as the `line` of the error, which includes two lines that `new Function` adds
  const line_of = async code => (await runInBrowserSandbox( code, null, 5000 )).errorLine;
  assert.strictEqual( await line_of( 'const a = 1;\nthrow new Error( "q" );' ), 2 );
  assert.strictEqual( await line_of( 'const e = new Error( "q" ); e.stack = "anonymous@"; e.line = 5; throw e;' ), 3 );
  assert.strictEqual( await line_of( 'throw "the reason"' ), null );
} );

test( 'LlmJsSandbox.js: runs the code in a worker, so an endless loop does not stop the page', async () => {
  assert.strictEqual( (await runInBrowserSandbox( '2 + 2', null, 5000 )).num_workers, 1 );
  const answer = await runInBrowserSandbox( 'while(true){}', null, 300 );
  assert.strictEqual( answer.timedOut, true );
  assert.strictEqual( answer.num_workers, 1 );
} );

test( 'QuickJsSandbox.cpp: gives the same values as LlmJsSandbox.js', () => {
  const run = vm.runInNewContext( read( 'target/mcp_stdio/QuickJsSandbox.cpp' ).match( /R"JS\(([^]*?)\)JS"/ )[1] );
  for( const [code, expected] of sandbox_expressions ){
    const answer = JSON.parse( run( code, '{"a": 21}' ) );
    assert.deepStrictEqual( JSON.parse( answer.resultJson ), expected, code );
  }
} );


/* ---- Dropping files on the main window (src/js_inline/InterSpec.js), and on the batch tool ---- */

/** Makes what a page needs to upload files.  `sent` has what was uploaded, and to where. */
function makeUploadPage( statuses ){
  const page = { console: quiet, setTimeout: () => 0, clearTimeout(){}, sent: [], alerts: [], messages: [] };
  page.window = page;
  page._IS = { ForegroundUpUrl: 'fore', BackgroundUpUrl: 'back', SecondUpUrl: 'second' };
  page.alert = msg => page.alerts.push( msg );
  page.Wt = { emit: (id, signal, msg) => page.messages.push( msg ) };
  page.FormData = class { append( name, file ){ this.file = file; } };
  page.XMLHttpRequest = class {
    constructor(){ this.upload = { addEventListener(){} }; this.headers = {}; }
    open( method, url ){ this.url = url; }
    setRequestHeader( name, value ){ this.headers[name] = value; }
    addEventListener(){}
    send( body ){
      const by_path = !!this.headers['Is-File-Path'];
      page.sent.push( this.url + ' ' + (by_path ? JSON.parse( body ).fullpath : body.file.name) );
      this.readyState = 4;
      this.status = statuses.length ? statuses.shift() : 200;
      this.statusText = 'status text';
      this.responseText = 'response text';
      (this.status ? this.onload : this.onerror)();
    }
  };
  return page;
}//makeUploadPage

const dropEvent = names => ({ preventDefault(){}, stopPropagation(){}, dataTransfer: { files: names.map( name => ({ name }) ) } });

/** Drops files on the main window; `native_paths` is what the macOS app gives. */
function dropOnWindow( names, native_paths, statuses ){
  const source = read( 'src/js_inline/InterSpec.js' );
  const start = source.indexOf( 'var urlIdFromName' ), end = source.indexOf( 'target.addEventListener("dragover"' );
  assert.ok( (start > 0) && (end > start) );

  const page = makeUploadPage( statuses || [] );
  if( native_paths )
    page._IS.dragOverFilePaths = { time: new Date(), filenames: native_paths };
  page.document = { getElementById: () => null, querySelector: () => ({ id: 'x' }), addEventListener(){} };
  page.target = { insertAdjacentHTML(){}, dataset: {} };
  vm.createContext( page );
  vm.runInContext( source.slice( start, end ) + '\n;window.uploadFcn = uploadFcn;', page );
  page.uploadFcn( dropEvent( names ), 'ForegroundUpUrl' );
  return page;
}//dropOnWindow

test( 'InterSpec.js: names that say foreground, background, or known are used as such', () => {
  const uploads = names => dropOnWindow( names ).sent;

  assert.deepStrictEqual( uploads( ['Interceptor_back.n42', 'Interceptor_fore.n42'] ),
                          ['fore Interceptor_fore.n42', 'back Interceptor_back.n42'] );
  assert.deepStrictEqual( uploads( ['background_winter.n42', 'Cs137_known.n42'] ),
                          ['back background_winter.n42', 'second Cs137_known.n42'] );
  assert.deepStrictEqual( uploads( ['item5.n42', 'item5_bg.n42', 'item5_known.n42'] ),
                          ['fore item5.n42', 'back item5_bg.n42', 'second item5_known.n42'] );
  assert.deepStrictEqual( uploads( ['i-winter.n42', 'b-winter.n42', 'k-winter.n42'] ),
                          ['fore i-winter.n42', 'back b-winter.n42', 'second k-winter.n42'] );

  // Names that always worked
  assert.deepStrictEqual( uploads( ['i-1.n42', 'b-1.n42', 'k-1.n42'] ), ['fore i-1.n42', 'back b-1.n42', 'second k-1.n42'] );
  for( const name of ['Cs137_known.n42', 'known_src.n42', 'backyard.n42', 'bkg_check.n42'] )
    assert.deepStrictEqual( uploads( ['b-' + name, 'i-' + name] ), ['fore i-' + name, 'back b-' + name] );
  assert.deepStrictEqual( uploads( ['k-known_src.n42', 'b-known_src.n42', 'i-known_src.n42'] ),
                          ['fore i-known_src.n42', 'back b-known_src.n42', 'second k-known_src.n42'] );
  assert.deepStrictEqual( uploads( ['K-40_fore.n42', 'K-40_back.n42'] ), ['fore K-40_fore.n42', 'back K-40_back.n42'] );
  assert.deepStrictEqual( uploads( ['K-40_item1.n42', 'K-40_bkg.n42'] ), ['fore K-40_item1.n42', 'back K-40_bkg.n42'] );
  assert.deepStrictEqual( uploads( ['B-fore.n42', 'B-back.n42'] ), ['fore B-fore.n42', 'back B-back.n42'] );
  assert.deepStrictEqual( uploads( ['unknown.n42', 'BKG.n42', 'calib.n42'] ),
                          ['fore unknown.n42', 'back BKG.n42', 'second calib.n42'] );
  assert.deepStrictEqual( uploads( ['backpack_item3.n42', 'bgd.n42', 'kwn.n42'] ),
                          ['fore backpack_item3.n42', 'back bgd.n42', 'second kwn.n42'] );
  assert.deepStrictEqual( uploads( ['item3_backscatter.n42', 'back.n42'] ), ['fore item3_backscatter.n42', 'back back.n42'] );
  assert.deepStrictEqual( uploads( ['interdicted.n42', 'abg1.n42', 'check.n42'] ),
                          ['fore interdicted.n42', 'back abg1.n42', 'second check.n42'] );
  assert.deepStrictEqual( uploads( ['backpack.n42', 'IOI.n42'] ), ['fore IOI.n42', 'back backpack.n42'] );

  const refused = dropOnWindow( ['a_back.n42', 'b_back.n42'] );
  assert.deepStrictEqual( [refused.sent.length, refused.messages.length], [0, 1] );
} );

test( 'InterSpec.js: the nuclide "I-131" at the start of a name is not the prefix "i-"', () => {
  const uploads = names => dropOnWindow( names ).sent;

  // Names that always worked; here it can also be item 131
  assert.deepStrictEqual( uploads( ['i-131.n42', 'b-131.n42', 'k-131.n42'] ), ['fore i-131.n42', 'back b-131.n42', 'second k-131.n42'] );
  assert.deepStrictEqual( uploads( ['I-131.n42', 'bkg.n42'] ), ['fore I-131.n42', 'back bkg.n42'] );
  assert.deepStrictEqual( uploads( ['i-1_back.n42', 'b-1.n42'] ), ['fore i-1_back.n42', 'back b-1.n42'] );

  assert.deepStrictEqual( uploads( ['I-131_fore.n42', 'I-131_bkg.n42'] ), ['fore I-131_fore.n42', 'back I-131_bkg.n42'] );
  assert.deepStrictEqual( uploads( ['I-125_item1.n42', 'I-125_background.n42'] ),
                          ['fore I-125_item1.n42', 'back I-125_background.n42'] );
  assert.deepStrictEqual( uploads( ['I-131_fore.n42', 'I-131_calib.n42'] ), ['fore I-131_fore.n42', 'second I-131_calib.n42'] );
  assert.deepStrictEqual( uploads( ['I-131_unk.n42', 'I-131_known.n42'] ), ['fore I-131_unk.n42', 'second I-131_known.n42'] );

  // These have "cal" and "back" only as a part of another word
  for( const name of ['I-131_medical.n42', 'I-131_backpack.n42'] )
    assert.deepStrictEqual( uploads( [name, 'bkg.n42'] ), ['fore ' + name, 'back bkg.n42'] );
} );

test( 'InterSpec.js: a name with the prefix "k-" is the secondary spectrum, also with "back" in it', () => {
  const uploads = names => dropOnWindow( names ).sent;
  assert.deepStrictEqual( uploads( ['K-40_fore.n42', 'K-40_back.n42'] ), ['fore K-40_fore.n42', 'back K-40_back.n42'] );  //always worked
  assert.deepStrictEqual( uploads( ['i-gate.n42', 'k-back_gate.n42'] ), ['fore i-gate.n42', 'second k-back_gate.n42'] );
  assert.deepStrictEqual( uploads( ['i-gate.n42', 'b-gate.n42', 'k-bkg_gate.n42'] ),
                          ['fore i-gate.n42', 'back b-gate.n42', 'second k-bkg_gate.n42'] );
  assert.deepStrictEqual( uploads( ['K-42.n42', 'K-42_fore.n42', 'K-42_bkg.n42'] ), ['fore K-42_fore.n42', 'back K-42_bkg.n42', 'second K-42.n42'] );
} );

test( 'InterSpec.js: a "fore" that is a part of another word does not win over the prefixes "b-" and "k-"', () => {
  const uploads = names => dropOnWindow( names ).sent;
  for( const word of ['forest', 'forest_1', 'forests', 'forensics', 'foreign_src', 'before', 'day_before'] )
    assert.deepStrictEqual( uploads( [`i-${word}.n42`, `b-${word}.n42`, `k-${word}.n42`] ),
                            [`fore i-${word}.n42`, `back b-${word}.n42`, `second k-${word}.n42`] );

  // Names that always worked, e.g., of a detector named "B"
  assert.deepStrictEqual( uploads( ['B-DetForeground.n42', 'B-DetBackground.n42'] ),
                          ['fore B-DetForeground.n42', 'back B-DetBackground.n42'] );
  for( const word of ['fore', 'fore1', 'Foreground', '1_foregnd', 'DetFore', 'ForeSpectrum', 'ForeStrontium', 'TubeFore', 'TubeForeground'] ){
    assert.deepStrictEqual( uploads( [`B-${word}.n42`, 'B-back.n42'] ), [`fore B-${word}.n42`, 'back B-back.n42'] );
    assert.deepStrictEqual( uploads( [`K-${word}.n42`, 'bkg.n42'] ), [`fore K-${word}.n42`, 'back bkg.n42'] );
  }
} );

test( 'InterSpec.js: "cal", "check", and "fore" that are a part of another word do not say what a file is', () => {
  const uploads = names => dropOnWindow( names ).sent;

  // With the background, the other file is the foreground
  for( const name of ['Tc99m_medical.n42', 'local_source.n42', 'checkpoint5.n42'] )
    assert.deepStrictEqual( uploads( [name, 'bkg.n42'] ), ['fore ' + name, 'back bkg.n42'] );
  for( const word of ['forensics', 'forest', 'before'] )
    assert.deepStrictEqual( uploads( [word + '_item.n42', word + '_bkg.n42'] ), ['fore ' + word + '_item.n42', 'back ' + word + '_bkg.n42'] );

  // The same for the "unk", "inter" and "back" in these
  for( const word of ['trunk', 'winter', 'feedback'] )
    assert.deepStrictEqual( uploads( [word + '.n42', word + '_cal.n42'] ), ['fore ' + word + '.n42', 'second ' + word + '_cal.n42'] );

  // With a foreground, they are used as they always were
  assert.deepStrictEqual( uploads( ['local_source.n42', 'item.n42'] ), ['fore item.n42', 'second local_source.n42'] );
  assert.strictEqual( dropOnWindow( ['forest.n42', 'item.n42'] ).messages.length, 1 );
  assert.strictEqual( dropOnWindow( ['local_1.n42', 'local_2.n42'] ).messages.length, 1 );
} );

test( 'InterSpec.js: "cal", "check", and "fore" say what a file is, also when joined to other words', () => {
  const uploads = names => dropOnWindow( names ).sent;

  assert.deepStrictEqual( uploads( ['cal.n42', 'bkg.n42'] ), ['back bkg.n42', 'second cal.n42'] );
  assert.deepStrictEqual( uploads( ['item.n42', 'bkg.n42', 'cal.n42'] ), ['fore item.n42', 'back bkg.n42', 'second cal.n42'] );
  for( const name of ['calib.n42', 'Calibration.n42', 'DetCal.n42', 'NaICal.n42', 'cal_Cs137.n42', 'Cs137_cal2.n42', 'checksource.n42', 'Cs137check.n42'] ){
    assert.deepStrictEqual( uploads( ['item.n42', name] ), ['fore item.n42', 'second ' + name] );
    assert.deepStrictEqual( uploads( ['fore.n42', 'bkg.n42', name] ), ['fore fore.n42', 'back bkg.n42', 'second ' + name] );
  }
  for( const name of ['before_fore.n42', 'forensics_fore.n42', 'DetForeground.n42', 'foregnd.n42'] )
    assert.deepStrictEqual( uploads( ['bkg.n42', name] ), ['fore ' + name, 'back bkg.n42'] );
} );

test( 'InterSpec.js: a failed upload is reported, and does not stop the next file', () => {
  const too_large = dropOnWindow( ['fore.n42', 'back.n42'], null, [413] );
  assert.strictEqual( too_large.alerts.length, 1 );
  assert.match( too_large.alerts[0], /status text[^]*413[^]*response text/ );
  assert.deepStrictEqual( too_large.sent, ['fore fore.n42', 'back back.n42'] );

  assert.strictEqual( dropOnWindow( ['fore.n42'], null, [0] ).alerts.length, 1 );
} );

test( 'InterSpec.js: a dropped file is only matched to a path with its whole name', () => {
  const paths = ['/d/b-i-1.n42', '/d/i-1.n42'];
  assert.deepStrictEqual( dropOnWindow( ['b-i-1.n42', 'i-1.n42'], paths ).sent, ['fore /d/i-1.n42', 'back /d/b-i-1.n42'] );
  assert.deepStrictEqual( dropOnWindow( ['M\u00fcnchen 1%.n42'], ['/d/M\u00fcnchen 1%.n42'] ).sent, ['fore /d/M\u00fcnchen 1%.n42'] );
  assert.deepStrictEqual( dropOnWindow( ['i-1.n42'], ['/d/b-i-1.n42'] ).sent, ['fore i-1.n42'] );

  // The file is sent instead, if the path cant be read
  assert.deepStrictEqual( dropOnWindow( ['a.n42'], ['/d/a.n42'], [406] ).sent, ['fore /d/a.n42', 'fore a.n42'] );
} );

test( 'BatchGuiWidget.js: paths are only used for dropped files, with their whole name', () => {
  const setup = native_paths => {
    const page = makeUploadPage( [] );
    const element = () => ({ listeners: {}, style: {}, classList: { add(){}, remove(){} }, setAttribute(){}, appendChild(){},
                             addEventListener( type, fn ){ this.listeners[type] = fn; } });
    page.input = element();
    page.document = { createElement: () => page.input, querySelector: () => ({ dataset: { batchUploadIds: '[]' } }) };
    page.target = element();
    page._IS.dragOverFilePaths = { time: new Date(), filenames: native_paths };
    vm.createContext( page );
    vm.runInContext( read( 'InterSpec_resources/BatchGuiWidget.js' ) + '\n;BatchInputDropUploadSetup( target, "batch", true );', page );
    return page;
  };

  let page = setup( ['/d/Co60_det1.n42', '/d/det1.n42'] );
  page.target.listeners.drop( dropEvent( ['det1.n42', 'Co60_det1.n42'] ) );
  assert.deepStrictEqual( page.sent, ['batch /d/det1.n42', 'batch /d/Co60_det1.n42'] );

  // A file is dragged over the window, but not dropped, and then another with the same name is browsed to
  page = setup( ['/A/spec.n42'] );
  page.input.listeners.change( { preventDefault(){}, target: { files: [{ name: 'spec.n42' }] } } );
  assert.deepStrictEqual( page.sent, ['batch spec.n42'] );
} );


/* ---- Saving a picture of a chart ---- */

/** Gives the fill of the area inside of the axes in the picture of a chart, when the browser says it has the color `fill`. */
function savedChartAreaFill( file, chart_type, fill ){
  const source = read( file );
  const start = source.indexOf( chart_type + '.prototype.getStaticSvg = function' ), end = source.indexOf( '\n}', start );
  assert.ok( (start > 0) && (end > start) );

  const element = new Proxy( function(){}, { get: (target, key) => (key === 'innerHTML') ? '' : (key === Symbol.toPrimitive) ? () => '100' : element,
                                             apply: () => element } );
  const page = { window: null, console: quiet, document: { querySelector: selector => selector },
    getComputedStyle: selector => ({ fill: selector.startsWith( '#chartarea' ) ? fill : 'rgb(9, 9, 9)', background: 'rgb(90, 90, 90)' }) };
  page.window = page;
  page[chart_type] = function(){};
  vm.createContext( page );
  vm.runInContext( source.slice( start, end + 2 ), page );

  const chart = { svg: element, rectG: element, refLineInfo: element, mouseInfo: element, chart: { id: 'x' }, size: {} };
  const svg = page[chart_type].prototype.getStaticSvg.call( chart );
  return svg.match( /\.chartarea\{ *fill: *([^;]*);/ )[1].replace( / /g, '' );
}//savedChartAreaFill

for( const [file, chart_type] of [['external_libs/SpecUtils/d3_resources/SpectrumChartD3.js', 'SpectrumChartD3'],
                                  ['InterSpec_resources/D3TimeChart.js', 'D3TimeChart']] ){
  test( chart_type + '.js: the saved picture of a chart has its background color, also if it is black', () => {
    // Browsers give all colors like this
    for( const fill of ['rgb(32, 32, 32)', 'rgba(1, 2, 3, 0.5)', 'rgba(0, 0, 0, 0)', 'rgb(0, 0, 0)'] )
      assert.strictEqual( savedChartAreaFill( file, chart_type, fill ), fill.replace( / /g, '' ) );
  } );
}


/** Captures a picture of a chart as `ChartToImageData` in ClientImageRasterizer.cpp does; the browser says that the page and the chart have the
 background colors `page_color` and `chart_color`.  Returns the SVG that is drawn, and the color it is drawn on. */
function captureChart( format, page_color, chart_color ){
  const source = read( 'src/ClientImageRasterizer.cpp' );
  const start = source.indexOf( 'function( chart,', source.indexOf( '"ChartToImageData",' ) ), end = source.indexOf( '\n);', start );
  assert.ok( (start > 0) && (end > start) );
  const code = source.slice( start, end );
  assert.ok( !code.includes( '\\' ), 'WT_DECLARE_WT_MEMBER leaves out backslashes' );

  let result = null;
  const chart = { getStaticSvg: () => '<svg width="80"><rect/></svg>', svg: { attr: () => '80', node: () => 'chart' } };
  const page = { console: quiet, document: { querySelector: () => 'page' },
    getComputedStyle: element => ({ backgroundColor: (element === 'page') ? page_color : chart_color }),
    Wt: { WT: { SvgToImageData: (svg, format, width, height, color) => { result = { svg, color }; } } } };
  page.window = page;
  vm.runInNewContext( '(' + code + ')', page )( chart, format, 0, 1.0E6, (b, m, w, h, error) => assert.fail( error ) );
  return result;
}//captureChart

test( 'ClientImageRasterizer.cpp: the picture of a chart has the background of the page', () => {
  const dark = 'rgb(44, 45, 48)', white = 'rgb(255, 255, 255)', clear = 'rgba(0, 0, 0, 0)';
  for( const [page_color, expected] of [[dark, dark], ['rgb(0, 0, 0)', 'rgb(0, 0, 0)'], [white, white], [clear, white], ['transparent', white], ['', white]] )
    assert.strictEqual( captureChart( 'png', page_color, clear ).color, expected, page_color );

  // An SVG has its background as a style, unless the page is white, or the chart has its own background
  const svg_tag = (page_color, chart_color) => captureChart( 'svg', page_color, chart_color ).svg.match( /<svg[^>]*>/ )[0];
  assert.ok( svg_tag( dark, clear ).includes( 'style="background: ' + dark + ';"' ) );
  assert.ok( !svg_tag( white, clear ).includes( 'style' ) );
  assert.ok( !svg_tag( dark, 'rgb(1, 2, 3)' ).includes( 'style' ) );
} );


/* ---- The neutron axis of D3TimeChart.js ---- */

/** The labels of the neutron axis, or null if it is not shown, for the neutron counts of each second; `neutrons` is undefined for a file without
 a neutron detector.  `options` are those of the chart, and `zoom` the first and last time shown. */
function neutronAxisLabels( neutrons, options, zoom ){
  const page = { console: { ...quiet, assert: ok => assert.ok( ok ) }, document: { documentElement: {}, createElement: () => ({ style: { setProperty(){} } }) } };
  page.window = page;
  vm.createContext( page );
  vm.runInContext( read( 'external_libs/SpecUtils/d3_resources/d3.v3.min.js' ), page );
  vm.runInContext( read( 'InterSpec_resources/D3TimeChart.js' ), page );

  const num = 40, seconds = f => Array.from( { length: num }, (_, index) => f( index ) );
  const chart = Object.create( page.D3TimeChart.prototype );
  chart.options = { yAxisGammaNeutronRelMaxSf: 1, ...options };
  chart.margin = { top: 5, right: 0, bottom: 50, left: 60 };
  chart.state = { width: 800, height: 250, data: {} };

  const raw = { realTimes: seconds( () => 1 ), sampleNumbers: seconds( index => index + 1 ),
                gammaCounts: [{ detName: '', color: 'black', counts: seconds( index => 100 + index ), liveTimes: seconds( () => 1 ) }] };
  if( neutrons )
    raw.neutronCounts = [{ detName: '', color: 'green', counts: seconds( neutrons ), liveTimes: seconds( () => 1 ) }];

  const data = chart.formatDataFromRaw( raw );
  const shown = !!data.detectors[''].meta.isNeutronDetector && !chart.options.neutronsHidden;
  assert.strictEqual( chart.margin.right, shown ? 60 : 10 );
  if( !shown )
    return null;

  chart.state.data.formatted = [data];
  const domain = zoom ? chart.getYDomainsInRange( zoom, 0 ).yNeutronDomain : data.domains.yNeutron;
  const scale = chart.getScales( { x: data.domains.x, yGamma: data.domains.yGamma, yNeutron: domain } ).yScaleNeutron;
  return Array.from( scale.ticks( 3 ), scale.tickFormat( 3 ) );
}//neutronAxisLabels

test( 'D3TimeChart.js: the neutron axis goes to 1 if a neutron detector has no counts', () => {
  assert.strictEqual( neutronAxisLabels( undefined ), null );
  assert.strictEqual( neutronAxisLabels( () => 0, { neutronsHidden: true } ), null );
  assert.deepStrictEqual( neutronAxisLabels( () => 0 ), ['0.0', '0.5', '1.0'] );
  assert.deepStrictEqual( neutronAxisLabels( () => 0, { yAxisGammaNeutronRelMaxSf: 5 } ), ['0.0', '0.5', '1.0'] );
} );

test( 'D3TimeChart.js: the neutron axis goes to 1 when zoomed in to times with no neutron counts', () => {
  const first_half = index => (index < 20) ? 4 : 0;
  assert.deepStrictEqual( neutronAxisLabels( first_half ), ['0', '2', '4'] );
  assert.deepStrictEqual( neutronAxisLabels( first_half, {}, [15, 35] ), ['0', '2', '4'] );
  assert.deepStrictEqual( neutronAxisLabels( first_half, {}, [25, 35] ), ['0.0', '0.5', '1.0'] );
} );


/* ---- Which dialog is in front (src/SimpleDialog.cpp) ---- */

/** Calls a JavaScript function of SimpleDialog.cpp with `id`, and if it is modal.  `elements` are the [id, classes, z-index] of what is on the page, in the
 order they were opened; returns their styles afterwards. */
function callDialogFunction( name, elements, id, modal ){
  const source = read( 'src/SimpleDialog.cpp' );
  const start = source.indexOf( 'function( id', source.indexOf( '"' + name + '",' ) ), end = source.indexOf( '\n);', start );
  assert.ok( (start > 0) && (end > start) );

  const items = elements.map( ([id, classes, z], index) => ({ id, index, style: { zIndex: z, display: '' },
    get offsetWidth(){ return (this.style.display === 'none') ? 0 : 100; },
    classList: { contains: name => classes.split( ' ' ).includes( name ) },
    compareDocumentPosition( other ){ return (other.index > index) ? 4 : (other.index < index) ? 2 : 0; } }) );
  // Selectors like ".a,.b", or ".a:not(.b)"
  const select = selector => items.filter( item => selector.split( ',' ).some( s => {
    const [ , wanted, excluded ] = s.trim().match( /^\.([\w-]+)(?::not\(\.([\w-]+)\))?$/ );
    return item.classList.contains( wanted ) && !(excluded && item.classList.contains( excluded ));
  } ) );
  const page = { getComputedStyle: item => ({ zIndex: String( item.style.zIndex ) }), Node: { DOCUMENT_POSITION_FOLLOWING: 4 },
    document: { getElementById: id => items.find( item => item.id === id ) || null, querySelectorAll: select,
                querySelector: selector => select( selector )[0] || null } };
  vm.runInNewContext( '(' + source.slice( start, end ) + ')', page )( id, modal );
  return Object.fromEntries( items.map( item => [item.id, item.style] ) );
}//callDialogFunction

/** The z-indexes after `id` is brought to the front. */
const bringToFront = (elements, id) => Object.fromEntries( Object.entries( callDialogFunction( 'SimpleDialogBringToFront', elements, id, true ) )
                                                                 .map( ([id, style]) => [id, style.zIndex] ) );

test( 'SimpleDialog.cpp: a dialog is not brought in front of a dialog that was opened after it', () => {
  // As when a picture with a QR code is opened together with four spectra
  const elements = [ ['picture', 'Wt-dialog simple-dialog', 3300], ['batch', 'Wt-dialog simple-dialog', 4400],
                     ['question', 'Wt-dialog simple-dialog', 5500], ['cover', 'Wt-dialogcover', 5499],
                     ['window_buttons', 'window-controls-container', 5500], ['suggestions', 'suggestion', 10] ];
  for( const id of ['picture', 'batch', 'question', 'already_closed'] ){
    const z = bringToFront( elements, id );
    assert.deepStrictEqual( [z.picture, z.batch, z.question], [3300, 4400, 5500], id );
    assert.ok( (z.window_buttons > z.question) && (z.suggestions > z.question), id );
    assert.ok( (z.cover < z.question) && (z.cover > z.batch), id );
  }
} );

test( 'SimpleDialog.cpp: a dialog is brought in front of windows, and of the dialogs opened before it', () => {
  // The window was clicked, so is now above the dialogs
  const elements = [ ['older', 'Wt-dialog simple-dialog', 2200], ['window', 'Wt-dialog', 4401], ['dialog', 'Wt-dialog simple-dialog', 3300],
                     ['newer_window', 'Wt-dialog', 4402], ['menu_button', 'MobileMenuButton', 'auto'], ['window_buttons', 'window-controls-container', 2] ];
  const z = bringToFront( elements, 'dialog' );
  assert.ok( (z.dialog > z.window) && (z.dialog > z.newer_window) && (z.dialog > z.older) && (z.window_buttons > z.dialog) );
  assert.deepStrictEqual( [z.older, z.window, z.newer_window], [2200, 4401, 4402] );

  // The windows are then below the cover, so can not be clicked
  const cover = bringToFront( [...elements, ['upload', 'Wt-dialogcover UploadProgressCover', 9000], ['cover', 'Wt-dialogcover', 2199]], 'dialog' );
  assert.ok( (cover.cover === cover.dialog - 1) && (cover.cover > cover.newer_window) && (cover.upload === 9000) );

  // A window was clicked while two dialogs are open: the older one still does not get in front of the newer one
  const clicked = [ ['older', 'Wt-dialog simple-dialog', 2200], ['window', 'Wt-dialog', 4401], ['newer', 'Wt-dialog simple-dialog', 3300], ['cover', 'Wt-dialogcover', 3299] ];
  const after = bringToFront( clicked, 'older' );
  assert.ok( (after.older < after.cover) && (after.cover < after.newer) );

  // Also when it has no z-index
  assert.ok( bringToFront( [ ['window', 'Wt-dialog', 1100], ['dialog', 'Wt-dialog simple-dialog', 'auto'] ], 'dialog' ).dialog > 1100 );
} );

test( 'SimpleDialog.cpp: closing a dialog keeps the cover if other dialogs are open', () => {
  const picture = ['picture', 'Wt-dialog simple-dialog', 3300], batch = ['batch', 'Wt-dialog simple-dialog', 4400],
        question = ['question', 'Wt-dialog simple-dialog', 5500], cover = ['cover', 'Wt-dialogcover', 5499], tool = ['tool', 'Wt-dialog', 1100];
  const hidden = elements => Object.entries( callDialogFunction( 'SimpleDialogHide', elements, 'question' ) )
                                   .filter( ([id, style]) => (style.display === 'none') ).map( ([id]) => id );
  assert.deepStrictEqual( hidden( [picture, batch, question, cover] ), ['question'] );
  assert.deepStrictEqual( hidden( [tool, question, cover] ), ['question', 'cover'] );
} );


/* ---- DetectorPeakResponseJS.js ---- */

test( 'DetectorPeakResponseJS.js: interpolates efficiencies as the C++ does', () => {
  const DetectorPeakResponseJS = require( path.join( ROOT, 'InterSpec_resources/DetectorPeakResponseJS.js' ) );

  // The expected values are from DetectorPeakResponse::akimaInterpolate(...)
  const tables = [
    { pairs: [[60,0.10],[662,0.05],[2614,0.01]],
      expected: [[50,0.1],[60,0.1],[300,0.0800664],[662,0.05],[1000,0.0430738],[2614,0.01],[3000,0.01]] },
    { pairs: [[59.5,0.10],[122,0.55],[356,0.30],[661.7,0.15],[1332.5,0.08],[2614,0.04]],
      expected: [[80,0.2476],[200,0.466667],[500,0.216],[900,0.125133],[2000,0.059165]] },
    { pairs: [[40,0.05],[60,0.20],[80,0.45],[120,0.60],[200,0.52],[350,0.33],[660,0.18],[1170,0.11],[1330,0.10],[2614,0.05]],
      expected: [[50,0.125],[70,0.325],[90,0.520121],[100,0.569362],[150,0.573256],[250,0.453723],[300,0.386189],
                 [500,0.227888],[800,0.156606],[1000,0.126903],[1250,0.105],[2000,0.0739097]] }
  ];

  for( const { pairs, expected } of tables ){
    const drf = new DetectorPeakResponseJS( { efficiency: { form: 'kEnergyEfficiencyPairs', energyUnits: 1,
                                    pairs: pairs.map( p => ({ energy: p[0], efficiency: p[1] }) ) } } );
    for( const [energy, eff] of expected )
      assert.ok( Math.abs( drf.efficiency(energy) - eff ) < 1.0E-5*eff,
                 `${pairs.length} points, ${energy} keV: ${drf.efficiency(energy)}, not ${eff}` );
  }
} );


(async () => {
  let failures = 0;
  for( const { name, fn } of tests ){
    try{
      await fn();
      console.log( '  PASS  ' + name );
    }catch( e ){
      failures += 1;
      console.log( '  FAIL  ' + name + '\n          ' + ((e && e.message) || e) );
    }
  }
  fs.rmSync( tmpdir, { recursive: true, force: true } );
  console.log( `${tests.length - failures} of ${tests.length} passed` );
  process.exit( failures ? 1 : 0 );
})();
