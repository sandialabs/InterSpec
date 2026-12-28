/* InterSpec: an application to analyze spectral gamma radiation data.

  Copyright 2018 National Technology & Engineering Solutions of Sandia, LLC
  (NTESS). Under the terms of Contract DE-NA0003525 with NTESS, the U.S.
  Government retains certain rights in this software.

  Parent-side helper for the LLM `run_javascript` tool.

  Hosts a single off-screen, sandboxed iframe (origin = opaque, no
  same-origin) that runs untrusted JavaScript on behalf of the LLM, and
  routes results back to C++ via a Wt JSignal named "jsSandboxResult".

  Usage from C++:
    InterSpec.LlmJsSandbox.init('<wt-widget-id>');
    InterSpec.LlmJsSandbox.run('<requestId>', '<code>', <dataLiteral>, <timeoutMs>);
*/
(function(){
  if( typeof window.InterSpec === "undefined" )
    window.InterSpec = {};
  if( window.InterSpec.LlmJsSandbox )
    return;

  /* Runs in a Web Worker of the sandboxed iframe: installs a console shim,
     listens for postMessage, runs the supplied code inside a try/catch, and
     posts the result back. */
  const WORKER_JS =
    "(function(){\n" +
    "  var __stdout = [], __stderr = [];\n" +
    "  function __fmt(args){\n" +
    "    try {\n" +
    "      return Array.prototype.map.call(args, function(a){\n" +
    "        if( typeof a === 'string' ) return a;\n" +
    "        try { return JSON.stringify(a); } catch(e){ return String(a); }\n" +
    "      }).join(' ');\n" +
    "    } catch(e){ return ''; }\n" +
    "  }\n" +
    "  self.console = {\n" +
    "    log:   function(){ __stdout.push(__fmt(arguments)); },\n" +
    "    info:  function(){ __stdout.push(__fmt(arguments)); },\n" +
    "    debug: function(){ __stdout.push(__fmt(arguments)); },\n" +
    "    warn:  function(){ __stderr.push(__fmt(arguments)); },\n" +
    "    error: function(){ __stderr.push(__fmt(arguments)); }\n" +
    "  };\n" +
    "  self.addEventListener('message', function(ev){\n" +
    " console.error(\"Error from insideiframe\");" +
    "    var req = ev.data || {};\n" +
    "    var requestId = req.requestId;\n" +
    "    var code = req.code;\n" +
    "    var data = req.data;\n" +
    "    __stdout = []; __stderr = [];\n" +
    "    var startMs = Date.now();\n" +
    "    var result; var resultType = 'undefined';\n" +
    "    var errorMessage = null, errorLine = null, errorName = null;\n" +
    "    try {\n" +
    //"      var fn = new Function('data', code);\n" +
    // If the JS code is a single line eval like `2 + 2;` we want to get the statments value - but if its multi-line, the `return (...);` will throw, which then hopefully its last line returns a value.
    //  An ending `;`, and any comments after it, can not be inside the parentheses, so if it does not compile, it is
    //  tried without them.  (A `;` inside of a string may look like the ending one, but the code up to it does not compile.)
    "      var fn;\n" +
    "      try {\n" +
    "        fn = new Function('data', 'return (' + code + '\\n);');\n" +
    "      } catch(exprErr) {\n" +
    "        var ending = /^(?:[;\\s]|\\/\\/.*(?:[\\r\\n]|$)|\\/\\*(?:(?!\\*\\/)[^])*\\*\\/)*$/;\n" +
    "        for( var i = code.indexOf(';'); !fn && (i >= 0); i = code.indexOf(';', i + 1) ){\n" +
    "          if( ending.test( code.substring(i) ) ){\n" +
    "            try { fn = new Function('data', 'return (' + code.substring(0, i) + '\\n);'); } catch(e){}\n" +
    "          }\n" +
    "        }\n" +
    "        if( !fn )\n" +
    "          fn = new Function('data', code);\n" +
    "      }\n" +
    "      result = fn(data);\n" +
    "      resultType = (result === null) ? 'null' : (typeof result);\n" +
    "    } catch(e){\n" +
    // `new Function` puts two lines of its own before the code, which are not counted here.  (The stack has the
    //  line of the code as `<anonymous>:4:7` in Chrome, and as `> Function:4:7` in Firefox; in Safari only the error
    //  has it.)  Chrome starts the stack with the error; Safari and Firefox leave it out.
    "      var stack = String( (e && e.stack) || '' ).replace( /(<anonymous>:|> Function:)(\\d+)/g, function(match, start, line){\n" +
    "        line = Math.max(line - 2, 1);\n" +
    "        if( errorLine === null ) errorLine = line;\n" +
    "        return start + line;\n" +
    "      });\n" +
    "      errorMessage = String(e);\n" +
    "      if( stack ) errorMessage = (stack.indexOf(errorMessage) === 0) ? stack : (errorMessage + '\\n' + stack);\n" +
    "      errorName = (e && e.name) ? String(e.name) : null;\n" +
    "      var line = (e instanceof Error) ? (e.lineNumber || e.line) : null;\n" +
    "      if( typeof line === 'number' ) errorLine = Math.max(line - 2, 1);\n" +
    "    }\n" +
    "    var resultJson = null, resultString = null;\n" +
    "    if( !errorMessage ){\n" +
    "      try {\n" +
    "        if( resultType === 'undefined' ){\n" +
    "          resultJson = null;\n" +
    "        } else if( resultType === 'function' || resultType === 'symbol' ){\n" +
    "          resultString = String(result);\n" +
    "        } else {\n" +
    "          resultJson = JSON.stringify(result, function(k, v){\n" +
    "            if( typeof v === 'number' && !isFinite(v) ) return String(v);\n" +
    "            if( typeof v === 'bigint' ) return v.toString();\n" +
    "            return v;\n" +
    "          });\n" +
    "          if( resultJson === undefined ){\n" +
    "            resultJson = null;\n" +
    "            resultString = String(result);\n" +
    "          }\n" +
    "        }\n" +
    "      } catch(e){\n" +
    "        resultJson = null;\n" +
    "        try { resultString = String(result); } catch(e2){ resultString = '[unserializable]'; }\n" +
    "      }\n" +
    "    }\n" +
    "    var elapsed = Date.now() - startMs;\n" +
    "    try {\n" +
    "      self.postMessage({\n" +
    "        requestId: requestId,\n" +
    "        resultJson: resultJson,\n" +
    "        resultString: resultString,\n" +
    "        resultType: resultType,\n" +
    "        stdout: __stdout,\n" +
    "        stderr: __stderr,\n" +
    "        errorMessage: errorMessage,\n" +
    "        errorName: errorName,\n" +
    "        errorLine: errorLine,\n" +
    "        executionTimeMs: elapsed\n" +
    "      });\n" +
    "    } catch(e){}\n" +
    "  });\n" +
    "})();\n";

  /* The HTML loaded into the sandboxed iframe via srcdoc.  The code is run in
     a worker, since in WebKit the iframe shares its thread with the parent
     page, so an endless loop would freeze InterSpec, including the timer that
     should stop it.  Removing the iframe stops its workers. */
  const SANDBOX_HTML =
    "<!doctype html><html><head><meta charset=\"utf-8\"></head><body><script>\n" +
    "(function(){\n" +
    "  var url = URL.createObjectURL( new Blob([" + JSON.stringify(WORKER_JS) + "], {type: 'text/javascript'}) );\n" +
    "  window.addEventListener('message', function(ev){\n" +
    "    var worker = new Worker( url );\n" +
    "    function finish(result){\n" +
    "      worker.terminate();\n" +
    "      parent.postMessage( result, '*' );\n" +
    "    }\n" +
    "    worker.onmessage = function(e){ finish( e.data ); };\n" +
    "    worker.onerror = function(e){\n" +
    "      finish({ requestId: ev.data.requestId, resultType: 'undefined',\n" +
    "               errorName: 'SandboxError', errorMessage: 'The sandbox failed: ' + (e.message || 'could not start') });\n" +
    "    };\n" +
    "    worker.postMessage( ev.data );\n" +
    "  });\n" +
    "})();\n" +
    "<\/script></body></html>";

  let bridgeId = null;     // Wt id of the LlmJsSandboxBridge container
  let iframe = null;       // Current iframe element (rebuilt after kill)
  const pending = {};      // requestId -> { timeoutHandle, timeoutMs }

  function buildIframe()
  {
    const f = document.createElement( "iframe" );
    f.setAttribute( "sandbox", "allow-scripts" );
    f.style.cssText = "position:absolute;left:-9999px;top:-9999px;width:1px;height:1px;border:0;";
    f.__ready = false;
    f.__queue = [];
    f.addEventListener( "load", function(){
      console.log("Sandbox iframe loaded");
      f.__ready = true;
      while( f.__queue.length ){
        const m = f.__queue.shift();
        try { f.contentWindow.postMessage( m, "*" ); } catch(e){}
      }
    });
    f.setAttribute( "srcdoc", SANDBOX_HTML );
    const container = document.getElementById( bridgeId );
    if( container )
      container.appendChild( f );
    else
      document.body.appendChild( f );
    return f;
  }

  function killIframe()
  {
    if( iframe ){
      try { iframe.parentNode && iframe.parentNode.removeChild(iframe); } catch(e){}
    }
    iframe = null;
  }

  function postResult( payload )
  {
    try {
      Wt.emit( bridgeId, "jsSandboxResult", JSON.stringify(payload) );
    } catch(e){
      try { console.error( "LlmJsSandbox: failed to emit result:", e ); } catch(e2){}
    }
  }

  /* The parent's message listener routes responses from the iframe back to
     the C++ side via the JSignal.  Stale (post-timeout) responses are
     dropped silently. */
  window.addEventListener( "message", function(ev){
    const d = ev.data || {};
    const requestId = d.requestId;
    if( !requestId || !pending[requestId] ) return;
    if( iframe && ev.source !== iframe.contentWindow ) return;
    const entry = pending[requestId];
    clearTimeout( entry.timeoutHandle );
    delete pending[requestId];
    postResult({
      requestId: requestId,
      timedOut: false,
      resultJson: d.resultJson,
      resultString: d.resultString,
      resultType: d.resultType,
      stdout: d.stdout || [],
      stderr: d.stderr || [],
      errorMessage: d.errorMessage,
      errorName: d.errorName,
      errorLine: d.errorLine,
      executionTimeMs: d.executionTimeMs
    });
  });

  window.InterSpec.LlmJsSandbox = {
    init: function( id ){
      bridgeId = id;
    },

    run: function( requestId, code, data, timeoutMs ){
      console.log( "In run" );

      if( !bridgeId ){
        try { console.error( "LlmJsSandbox.run() called before init()" ); } catch(e){}
        return;
      }

      const safeTimeout = Math.min( Math.max( parseInt(timeoutMs, 10) || 5000, 1 ), 30000 );

      // The iframe goes with the bridges DOM element if Wt re-creates it (e.g., when the assistant is
      //  moved between the tool tabs and a window), so make a new one if needed.
      if( !iframe || !iframe.isConnected )
        iframe = buildIframe();

      console.log( "Built iframe run" );

      const handle = setTimeout( function(){
        console.log( "Timeout is firing" );
        if( !pending[requestId] ) return;
        console.log( "Timeout is doing somethign" );
        /* Snapshot all in-flight requests before tearing down the iframe -
           every one of them is now lost, so each gets a timedOut response. */
        const inflight = Object.keys( pending );
        killIframe();
        inflight.forEach( function( id ){
          const e = pending[id];
          if( !e ) return;
          clearTimeout( e.timeoutHandle );
          delete pending[id];
          const isMe = (id === requestId);
          postResult({
            requestId: id,
            timedOut: true,
            resultJson: null,
            resultString: null,
            resultType: "undefined",
            stdout: [],
            stderr: [],
            errorMessage: isMe
              ? ("Execution exceeded " + safeTimeout + "ms timeout; sandbox terminated")
              : "Aborted: a sibling request exceeded its timeout and the sandbox was terminated",
            errorName: "TimeoutError",
            errorLine: null,
            executionTimeMs: isMe ? safeTimeout : 0
          });
        });
      }, safeTimeout + 50 );

      pending[requestId] = { timeoutHandle: handle, timeoutMs: safeTimeout };

      const message = { requestId: requestId, code: code, data: data, timeoutMs: safeTimeout };
      if( iframe.__ready ){
        try {
          console.log( "Posting message to iframe.", message );
          iframe.contentWindow.postMessage( message, "*" );
        } catch(e){
          console.log( "Caught exception posting message to iframe." );
          clearTimeout( handle );
          delete pending[requestId];
          postResult({
            requestId: requestId,
            timedOut: false,
            resultJson: null,
            resultString: null,
            resultType: "undefined",
            stdout: [],
            stderr: [],
            errorMessage: "Failed to dispatch to sandbox: " + (e && e.message ? e.message : String(e)),
            errorName: "DispatchError",
            errorLine: null,
            executionTimeMs: 0
          });
        }
      } else {
        iframe.__queue.push( message );
      }
    }
  };
})();
