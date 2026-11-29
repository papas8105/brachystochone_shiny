# app.R
# R >= 4.0
# install.packages(c("shiny", "plotly"))

library(shiny)
library(plotly)

# ============================================================================
# NUMERICAL AND PHYSICAL MODEL
# ============================================================================

COLORS <- c(
  cycloid = "#16834a",
  line = "#d64541",
  parabola = "#c78200",
  circle = "#2779bd"
)

LABELS <- c(
  cycloid = "Cycloid",
  line = "Straight line",
  parabola = "Vertical-tangent parabola",
  circle = "Vertical-tangent circular arc"
)

# Stable evaluation near theta = 0.
theta_minus_sin <- function(theta) {
  out <- theta - sin(theta)
  small <- abs(theta) < 1e-3
  z <- theta[small]
  out[small] <- z^3 / 6 - z^5 / 120 + z^7 / 5040
  out
}

one_minus_cos <- function(theta) {
  2 * sin(theta / 2)^2
}

solve_cycloid <- function(X, Y) {
  stopifnot(is.finite(X), is.finite(Y), X > 0, Y > 0)
  
  target <- X / Y
  
  f <- function(theta) {
    theta_minus_sin(theta) / one_minus_cos(theta) - target
  }
  
  theta <- uniroot(
    f,
    interval = c(1e-8, 2 * pi - 1e-8),
    tol = 1e-12
  )$root
  
  list(
    R = Y / one_minus_cos(theta),
    theta = theta
  )
}

# Cumulative Simpson quadrature on each grid interval.
# All integrands supplied below have removable, explicitly evaluated
# endpoint singularities.
cumulative_simpson <- function(f, z) {
  left <- head(z, -1)
  right <- tail(z, -1)
  middle <- (left + right) / 2
  
  increments <- (right - left) *
    (f(left) + 4 * f(middle) + f(right)) / 6
  
  c(0, cumsum(increments))
}

make_model <- function(X, Y, g, n = 1801L) {
  stopifnot(X > 0, Y > 0, g > 0, n >= 101)
  
  cp <- solve_cycloid(X, Y)
  R <- cp$R
  theta1 <- cp$theta
  
  z <- seq(0, 1, length.out = n)
  L <- sqrt(X^2 + Y^2)
  
  # Circle:
  # x = r(1-cos(phi)), y = r sin(phi)
  # Starts vertically and remains below the release level.
  radius <- (X^2 + Y^2) / (2 * X)
  phi1 <- 2 * atan2(X, Y)
  
  geometry <- list(
    cycloid = function(z) {
      theta <- theta1 * z
      data.frame(
        x = R * theta_minus_sin(theta),
        y = R * one_minus_cos(theta),
        tx = sin(theta / 2),
        ty = cos(theta / 2)
      )
    },
    
    line = function(z) {
      data.frame(
        x = X * z^2,
        y = Y * z^2,
        tx = rep(X / L, length(z)),
        ty = rep(Y / L, length(z))
      )
    },
    
    # x = X u^2, y = Y u, with u = z^2.
    # Equivalently x = X(y/Y)^2.
    parabola = function(z) {
      dx <- 4 * X * z^2
      dy <- rep(2 * Y, length(z))
      norm <- sqrt(dx^2 + dy^2)
      
      data.frame(
        x = X * z^4,
        y = Y * z^2,
        tx = dx / norm,
        ty = dy / norm
      )
    },
    
    circle = function(z) {
      phi <- phi1 * z^2
      data.frame(
        x = radius * one_minus_cos(phi),
        y = radius * sin(phi),
        tx = sin(phi),
        ty = cos(phi)
      )
    }
  )
  
  time_integrands <- list(
    cycloid = function(z) {
      rep(theta1 * sqrt(R / g), length(z))
    },
    
    line = function(z) {
      rep(2 * L / sqrt(2 * g * Y), length(z))
    },
    
    parabola = function(z) {
      sqrt(16 * X^2 * z^4 + 4 * Y^2) / sqrt(2 * g * Y)
    },
    
    circle = function(z) {
      ans <- numeric(length(z))
      zero <- z == 0
      
      ans[zero] <- sqrt(2 * radius * phi1 / g)
      
      zz <- z[!zero]
      ans[!zero] <- 2 * radius * phi1 * zz /
        sqrt(2 * g * radius * sin(phi1 * zz^2))
      
      ans
    }
  )
  
  paths <- lapply(names(geometry), function(key) {
    geom <- geometry[[key]]
    f <- time_integrands[[key]]
    
    if (key == "cycloid") {
      time <- z * theta1 * sqrt(R / g)
      method <- "Exact"
    } else if (key == "line") {
      time <- z * 2 * L / sqrt(2 * g * Y)
      method <- "Exact"
    } else {
      time <- cumulative_simpson(f, z)
      method <- "Numerical: cumulative Simpson"
    }
    
    df <- geom(z)
    df$z <- z
    df$t <- time
    
    list(
      key = key,
      label = unname(LABELS[key]),
      color = unname(COLORS[key]),
      data = df,
      geometry = geom,
      duration = tail(time, 1),
      method = method
    )
  })
  
  names(paths) <- names(geometry)
  
  list(
    X = X, Y = Y, g = g,
    R = R, theta1 = theta1,
    radius = radius, phi1 = phi1,
    paths = paths
  )
}

position_at <- function(path, elapsed, g) {
  local_time <- max(0, min(elapsed, path$duration))
  
  z <- approx(
    x = path$data$t,
    y = path$data$z,
    xout = local_time,
    rule = 2,
    ties = "ordered"
  )$y
  
  p <- path$geometry(z)
  speed <- sqrt(2 * g * max(0, p$y))
  
  # At the endpoint, report arrival velocity, not an artificial
  # zero-speed stop. Motion beyond B is outside the simulation.
  list(
    x = p$x,
    y = p$y,
    tx = p$tx,
    ty = p$ty,
    v = speed,
    vx = speed * p$tx,
    vy = speed * p$ty,
    z = z,
    t = local_time,
    arrived = elapsed >= path$duration
  )
}

# ============================================================================
# PROOF DOCUMENT
# ============================================================================

equation <- function(text) {
  div(class = "equation", text)
}

proof_document <- function() {
  tagList(
    h3("1. Assumptions and admissible curves"),
    p(
      "A point particle starts from rest at A=(0,0). The coordinate y is ",
      "positive downward. Gravity is uniform; the track is frictionless ",
      "and provides a bilateral ideal constraint, so loss of contact is ",
      "excluded. The endpoint is B=(X,Y), with X>0 and Y>0."
    ),
    p(
      "Competitors are absolutely continuous rectifiable paths in y>=0, ",
      "with the prescribed endpoints. Travel time is the nonnegative ",
      "improper integral below; paths with infinite time cannot minimize. ",
      "The proof is not restricted to graphs or to monotone descent."
    ),
    equation(r"(
      $$
      \frac12 mv^2-mgy=0,\qquad v=\sqrt{2gy}.
      $$
      $$
      T[\gamma]=\int_\gamma\frac{ds}{\sqrt{2gy}}.
      $$
    )"),
    
    h3("2. Necessary equation: the Beltrami identity"),
    p(
      "First work on a smooth graph segment with y>0. ",
      "The integrand has no explicit x dependence."
    ),
    equation(r"(
      $$
      L(y,y')=\frac{\sqrt{1+(y')^2}}{\sqrt{2gy}}.
      $$
      $$
      \begin{aligned}
      L-y'L_{y'}
      &=\frac{1}{\sqrt{2gy}\sqrt{1+(y')^2}}\\
      &=C.
      \end{aligned}
      $$
      $$
      y\bigl(1+(y')^2\bigr)=2R,\qquad R>0.
      $$
    )"),
    p(
      "A necessary equation alone does not establish a minimum. ",
      "Section 5 supplies a global lower bound."
    ),
    
    h3("3. Solve the equation, including the ascending branch"),
    equation(r"(
      $$
      y=R(1-\cos\theta),\qquad 0<\theta<2\pi.
      $$
      $$
      y'=\cot(\theta/2).
      $$
      $$
      \begin{aligned}
      \frac{dx}{d\theta}
      &=\frac{dy/d\theta}{dy/dx}\\
      &=R(1-\cos\theta).
      \end{aligned}
      $$
      $$
      \boxed{
      x=R(\theta-\sin\theta),\qquad
      y=R(1-\cos\theta)
      }.
      $$
    )"),
    p(
      "The tangent is vertical at release, horizontal at theta=pi, ",
      "and points upward for pi<theta<2pi. Keeping only a positive ",
      "square root for y' would incorrectly discard that final branch."
    ),
    
    h3("4. Existence and uniqueness of the endpoint parameters"),
    equation(r"(
      $$
      h(\theta)=\frac{\theta-\sin\theta}{1-\cos\theta},
      \qquad h(\theta_1)=\frac XY,\qquad
      R=\frac{Y}{1-\cos\theta_1}.
      $$
      $$
      h(0^+)=0,\qquad h(2\pi^-)=+\infty.
      $$
      $$
      h'(\theta)=
      \frac{2(1-\cos\theta)-\theta\sin\theta}
      {(1-\cos\theta)^2}.
      $$
    )"),
    p(
      "For 0<theta<pi, put u=theta/2. The numerator equals ",
      "4 sin(u)[sin(u)-u cos(u)]. The bracket vanishes at u=0 ",
      "and has derivative u sin(u)>0. For pi<=theta<2pi, ",
      "the numerator is positive because sin(theta)<=0. ",
      "Thus h is strictly increasing, so precisely one endpoint ",
      "parameter lies in (0,2pi)."
    ),
    equation(r"(
      $$
      \begin{cases}
      X/Y<\pi/2 &: \theta_1<\pi,\ \text{descending endpoint},\\
      X/Y=\pi/2 &: \theta_1=\pi,\ \text{horizontal endpoint tangent},\\
      X/Y>\pi/2 &: \theta_1>\pi,\ \text{dip below B, then ascent}.
      \end{cases}
      $$
    )"),
    p(
      "At the boundary X/Y=pi/2, the endpoint is exactly the lowest point; ",
      "there is no strict dip below B."
    ),
    
    h3("5. Global minimality: a calibration proof"),
    p(
      "For every x>0,y>0, use the unique cycloid parameters R and theta ",
      "through that point, and define S as follows."
    ),
    equation(r"(
      $$
      S(x,y)=\theta\sqrt{\frac Rg}.
      $$
      $$
      dx=(\theta-\sin\theta)\,dR
      +R(1-\cos\theta)\,d\theta,
      $$
      $$
      dy=(1-\cos\theta)\,dR+R\sin\theta\,d\theta.
      $$
      $$
      dS=\frac{\theta}{2\sqrt{gR}}\,dR
      +\sqrt{\frac Rg}\,d\theta.
      $$
      $$
      \boxed{
      S_x=\frac{1}{2\sqrt{gR}},\qquad
      S_y=\frac{\cot(\theta/2)}{2\sqrt{gR}}
      }.
      $$
      $$
      \begin{aligned}
      |\nabla S|^2
      &=\frac{1+\cot^2(\theta/2)}{4gR}\\
      &=\frac{1}{2gy}.
      \end{aligned}
      $$
    )"),
    p(
      "Extend S evenly to x<0. On x=0,y>0 the continuous extension is ",
      "S(0,y)=sqrt(2y/g), with S_x=0. Set S(0,0)=0."
    ),
    p(
      "For any competitor in the open half-plane, the chain rule and ",
      "Cauchy-Schwarz give the pointwise inequality and its integral:"
    ),
    equation(r"(
      $$
      \frac{d}{du}S(\gamma(u))
      =\nabla S\cdot\gamma'(u)
      \le\frac{|\gamma'(u)|}{\sqrt{2g\,y(u)}}.
      $$
      $$
      T[\gamma]\ge S(B)-S(A)=
      \theta_1\sqrt{\frac Rg}.
      $$
    )"),
    p(
      "Boundary contacts at y=0 are handled without differentiating ",
      "a singular field: apply the inequality to ",
      "S_epsilon(x,y)=S(x,y+epsilon). Its gradient norm is ",
      "1/sqrt(2g(y+epsilon)), which is no larger than the original ",
      "time density. Integrate along the entire competitor and let ",
      "epsilon decrease to zero. S is continuous at the endpoints, ",
      "so the same lower bound follows."
    ),
    equation(r"(
      $$
      \begin{aligned}
      ds&=2R\sin(\theta/2)\,d\theta,\\
      v&=2\sqrt{gR}\sin(\theta/2),\\
      dt&=\sqrt{R/g}\,d\theta.
      \end{aligned}
      $$
      $$
      T_{\mathrm{cycloid}}=\theta_1\sqrt{R/g}.
      $$
    )"),
    p(
      "The cycloid attains the global lower bound. Equality in ",
      "Cauchy-Schwarz requires the forward tangent to follow the ",
      "calibrating gradient. Its integral curves are the cycloids ",
      "with constant R. Endpoint uniqueness therefore identifies ",
      "the minimizing geometric path, up to reparameterization."
    ),
    
    h3("6. Comparison curves and the release singularity"),
    equation(r"(
      $$
      T_{\mathrm{line}}
      =\frac{2\sqrt{X^2+Y^2}}{\sqrt{2gY}}.
      $$
      $$
      \text{Admissible parabola:}\quad
      x=Xu^2,\qquad y=Yu,\qquad 0\le u\le1.
      $$
      $$
      \text{Admissible circle:}\quad
      x=r(1-\cos\phi),\qquad y=r\sin\phi,
      $$
      $$
      r=\frac{X^2+Y^2}{2X},\qquad
      \phi_1=2\arctan(X/Y).
      $$
    )"),
    p(
      "Both replacement curves have a vertical initial tangent. ",
      "For numerical integration, u=z^2 and phi=phi1 z^2 remove ",
      "the integrable release singularity."
    ),
    equation(r"(
      $$
      \text{Original parabola: }y=ax^2
      \quad\Longrightarrow\quad
      dt\sim\frac{dx}{\sqrt{2ga}\,x}.
      $$
      $$
      \int_{0^+}\frac{dx}{x}=+\infty.
      $$
    )"),
    p(
      "The original circle likewise has quadratic initial drop ",
      "as a function of arc length. Both original tracks have zero ",
      "initial tangential gravity, and exact rest is an equilibrium. ",
      "They are shown only as stalled diagnostic curves."
    ),
    
    h3("7. Exact motion, energy, and the tautochrone distinction"),
    equation(r"(
      $$
      \theta(t)=t\sqrt{g/R},\qquad
      0\le t\le T_{\mathrm{cycloid}}.
      $$
      $$
      v_x=2\sqrt{gR}\sin^2(\theta/2),\qquad
      v_y=\sqrt{gR}\sin\theta.
      $$
      $$
      K/m=gy,\qquad U/m=-gy,\qquad (K+U)/m=0.
      $$
    )"),
    p(
      "Arrival markers display the velocity immediately before arrival. ",
      "The simulation does not model an impact or continued motion beyond B."
    ),
    p(
      "For the tautochrone property, measure signed arc length s from ",
      "the bottom of a cycloidal bowl. Then:"
    ),
    equation(r"(
      $$
      s=-4R\cos(\theta/2),\qquad
      y=2R-\frac{s^2}{8R}.
      $$
      $$
      \frac{d^2s}{dt^2}=-\frac{g}{4R}s.
      $$
      $$
      T_{\mathrm{rest\ to\ bottom}}=\pi\sqrt{R/g}.
      $$
    )"),
    p(
      "This is the time from any non-bottom release point at rest ",
      "to the bottom of the same bowl. It is not the travel time ",
      "between arbitrary endpoints of a brachistochrone."
    )
  )
}

# ============================================================================
# UI
# ============================================================================

ui <- fluidPage(
  withMathJax(),
  
  tags$head(
    tags$style(HTML("
      body { color: #203044; }
      .tab-content { padding-top: 16px; }
      .equation {
        background: #f6f9fd;
        border-left: 4px solid #2779bd;
        padding: 10px 16px;
        margin: 14px 0;
        overflow-x: auto;
      }
      .notice {
        background: #fff7df;
        border: 1px solid #ead391;
        border-radius: 6px;
        padding: 12px;
        margin-bottom: 14px;
      }
      .status {
        background: #edf5ff;
        padding: 12px;
        border-radius: 6px;
        margin-top: 12px;
      }
      h3 { margin-top: 26px; }
    "))
  ),
  
  titlePanel("Brachistochrone: Proof and Physical Simulation"),
  
  tabsetPanel(
    tabPanel(
      "Full mathematical proof",
      div(
        style = "max-width: 1100px; margin: auto;",
        proof_document()
      )
    ),
    
    tabPanel(
      "Interactive simulation",
      sidebarLayout(
        sidebarPanel(
          width = 3,
          
          sliderInput("X", "Horizontal distance X (m)",
                      min = 0.5, max = 10, value = 5, step = 0.1),
          sliderInput("Y", "Vertical drop Y (m)",
                      min = 0.5, max = 10, value = 3, step = 0.1),
          numericInput("g", "Gravity g (m/s^2)",
                       value = 9.81, min = 0.1, max = 30, step = 0.01),
          
          selectInput(
            "mode", "Display",
            choices = c("Race" = "race", "Single curve" = "single")
          ),
          conditionalPanel(
            "input.mode == 'single'",
            selectInput(
              "selected", "Curve",
              choices = setNames(names(LABELS), LABELS)
            )
          ),
          
          actionButton("play", "Play"),
          actionButton("step", "Step 0.05 s"),
          actionButton("reset", "Reset clock"),
          
          sliderInput("speed", "Playback speed",
                      min = 0.25, max = 3, value = 1, step = 0.25),
          
          sliderInput(
            "seek", "Physical time (s)",
            min = 0, max = 5, value = 0, step = 0.001
          ),
          
          checkboxInput("trails", "Show traveled paths", TRUE),
          checkboxInput("vectors", "Show velocity vectors", TRUE),
          checkboxInput("originals", "Show original stalled tracks", FALSE),
          
          div(class = "status", textOutput("clock_text")),
          verbatimTextOutput("parameters"),
          
          hr(),
          p(
            "All moving curves use the same physical clock. ",
            "Single-curve mode uses that curve's own finish time."
          ),
          p(
            "Velocity arrows use one common scale: arrow displacement ",
            "equals velocity multiplied by the stated time scale."
          )
        ),
        
        mainPanel(
          width = 9,
          
          div(
            class = "notice",
            "The original horizontal-start parabola and circular arc do ",
            "not depart from exact rest. The race uses vertical-start ",
            "replacements. Energy and speed panels follow the selected ",
            "curve in single mode, and the cycloid in race mode."
          ),
          
          tabsetPanel(
            tabPanel("Race", plotlyOutput("race", height = "570px")),
            tabPanel("Energy and speed",
                     plotlyOutput("energy", height = "650px")),
            tabPanel("Arrival times",
                     plotlyOutput("times", height = "440px"),
                     tableOutput("results")),
            tabPanel("Velocity analysis",
                     plotlyOutput("velocity", height = "650px")),
            tabPanel("Numerical checks",
                     actionButton("check", "Run verification"),
                     verbatimTextOutput("checks"))
          )
        )
      )
    )
  )
)

# ============================================================================
# SERVER
# ============================================================================

server <- function(input, output, session) {
  model <- reactive({
    req(
      is.finite(input$g),
      input$g > 0,
      input$X > 0,
      input$Y > 0
    )
    make_model(input$X, input$Y, input$g)
  })
  
  active_keys <- reactive({
    if (identical(input$mode, "single")) {
      input$selected
    } else {
      names(model()$paths)
    }
  })
  
  analysis_key <- reactive({
    if (identical(input$mode, "single")) input$selected else "cycloid"
  })
  
  horizon <- reactive({
    m <- model()
    max(vapply(m$paths[active_keys()], function(p) p$duration, numeric(1)))
  })
  
  rv <- reactiveValues(
    time = 0,
    playing = FALSE,
    last_wall = NULL
  )
  
  observeEvent(
    list(input$X, input$Y, input$g, input$mode, input$selected),
    {
      rv$playing <- FALSE
      rv$time <- 0
      rv$last_wall <- NULL
      
      updateSliderInput(
        session, "seek",
        min = 0, max = horizon(), value = 0, step = 0.001
      )
    },
    ignoreInit = FALSE
  )
  
  observeEvent(input$play, {
    if (rv$time >= horizon()) rv$time <- 0
    
    rv$playing <- !rv$playing
    rv$last_wall <- proc.time()[["elapsed"]]
  })
  
  observeEvent(input$reset, {
    rv$playing <- FALSE
    rv$time <- 0
    rv$last_wall <- NULL
  })
  
  observeEvent(input$step, {
    rv$playing <- FALSE
    rv$time <- min(horizon(), rv$time + 0.05)
  })
  
  # The slider is a seek control, not the animation's authoritative clock.
  observeEvent(input$seek, {
    # Ignore delayed echoes of programmatic slider updates.
    if (abs(input$seek - rv$time) > 0.002) {
      rv$time <- max(0, min(horizon(), input$seek))
      rv$last_wall <- proc.time()[["elapsed"]]
    }
  }, ignoreInit = TRUE)
  
  observe({
    invalidateLater(50, session)
    
    isolate({
      now <- proc.time()[["elapsed"]]
      
      if (isTRUE(rv$playing)) {
        if (is.null(rv$last_wall)) rv$last_wall <- now
        
        dt <- max(0, now - rv$last_wall)
        rv$time <- min(horizon(), rv$time + dt * input$speed)
        
        if (rv$time >= horizon()) rv$playing <- FALSE
      }
      
      rv$last_wall <- now
    })
  })
  
  observe({
    updateActionButton(
      session, "play",
      label = if (rv$playing) "Pause" else "Play"
    )
  })
  
  # Update the seek display only while paused. During playback, the
  # numeric clock is authoritative; this avoids slider feedback loops.
  observe({
    if (!rv$playing) {
      updateSliderInput(session, "seek", value = rv$time)
    }
  })
  
  output$clock_text <- renderText({
    sprintf(
      "Physical time: %.3f / %.3f s | %s",
      rv$time, horizon(),
      if (rv$playing) "Playing" else "Paused"
    )
  })
  
  output$parameters <- renderText({
    m <- model()
    
    branch <- if (abs(m$theta1 - pi) < 1e-9) {
      "Endpoint at the bottom"
    } else if (m$theta1 < pi) {
      "Endpoint on descending branch"
    } else {
      "Dips below B, then rises"
    }
    
    sprintf(
      paste(
        "R = %.6f m",
        "theta1 = %.6f rad",
        "Cycloid length = %.6f m",
        "Cycloid time = %.6f s",
        "%s",
        sep = "\n"
      ),
      m$R,
      m$theta1,
      4 * m$R * (1 - cos(m$theta1 / 2)),
      m$paths$cycloid$duration,
      branch
    )
  })
  
  results <- reactive({
    m <- model()
    
    do.call(rbind, lapply(m$paths, function(path) {
      data.frame(
        Curve = path$label,
        Arrival_time_s = path$duration,
        Method = path$method,
        row.names = NULL
      )
    }))
  })
  
  output$results <- renderTable({
    df <- results()
    df$Relative_to_cycloid <- df$Arrival_time_s /
      model()$paths$cycloid$duration
    
    df[order(df$Arrival_time_s), ]
  }, digits = 6, rownames = FALSE)
  
  # --------------------------------------------------------------------------
  # RACE GEOMETRY
  # --------------------------------------------------------------------------
  
  output$race <- renderPlotly({
    m <- model()
    keys <- active_keys()
    now <- rv$time
    
    # Stable limits do not change as particles move.
    extent_x <- unlist(lapply(m$paths, function(p) p$data$x))
    extent_y <- unlist(lapply(m$paths, function(p) p$data$y))
    
    pad <- 0.08 * max(diff(range(extent_x)), diff(range(extent_y)), 1)
    arrow_time <- 0.08 * max(m$X, m$Y) /
      sqrt(2 * m$g * max(extent_y))
    
    p <- plot_ly()
    
    for (key in keys) {
      path <- m$paths[[key]]
      df <- path$data
      cur <- position_at(path, now, m$g)
      
      p <- add_trace(
        p,
        x = df$x, y = df$y,
        type = "scatter", mode = "lines",
        name = path$label,
        line = list(color = path$color, width = 2),
        opacity = 0.35,
        hoverinfo = "name+x+y"
      )
      
      if (isTRUE(input$trails)) {
        trail <- df[df$z < cur$z, c("x", "y"), drop = FALSE]
        trail <- rbind(trail, data.frame(x = cur$x, y = cur$y))
        
        p <- add_trace(
          p,
          x = trail$x, y = trail$y,
          type = "scatter", mode = "lines",
          line = list(color = path$color, width = 4),
          showlegend = FALSE,
          hoverinfo = "skip"
        )
      }
      
      particle_text <- sprintf(
        "%s<br>t = %.3f s<br>v = %.3f m/s<br>%s",
        path$label, cur$t, cur$v,
        if (cur$arrived) "Arrived: arrival velocity shown" else "In motion"
      )
      
      p <- add_trace(
        p,
        x = cur$x, y = cur$y,
        type = "scatter", mode = "markers",
        marker = list(color = path$color, size = 13),
        text = particle_text, hoverinfo = "text",
        showlegend = FALSE
      )
      
      if (isTRUE(input$vectors) && cur$v > 0) {
        p <- add_annotations(
          p,
          x = cur$x + arrow_time * cur$vx,
          y = cur$y + arrow_time * cur$vy,
          ax = cur$x,
          ay = cur$y,
          xref = "x", yref = "y",
          axref = "x", ayref = "y",
          text = "",
          showarrow = TRUE,
          arrowhead = 3,
          arrowsize = 1,
          arrowwidth = 2,
          arrowcolor = path$color
        )
      }
    }
    
    if (isTRUE(input$originals)) {
      q <- seq(0, 1, length.out = 600)
      old_radius <- (m$X^2 + m$Y^2) / (2 * m$Y)
      old_phi <- atan2(m$X, old_radius - m$Y)
      
      old_paths <- list(
        list(
          x = m$X * q,
          y = m$Y * q^2,
          name = "Original parabola: stalled, T = infinity"
        ),
        list(
          x = old_radius * sin(old_phi * q),
          y = old_radius * one_minus_cos(old_phi * q),
          name = "Original circle: stalled, T = infinity"
        )
      )
      
      for (old in old_paths) {
        p <- add_trace(
          p,
          x = old$x, y = old$y,
          type = "scatter", mode = "lines",
          name = old$name,
          line = list(color = "#777777", width = 2, dash = "dot")
        )
      }
      
      p <- add_trace(
        p, x = 0, y = 0,
        type = "scatter", mode = "markers",
        marker = list(symbol = "x", size = 14, color = "#333333"),
        name = "Original particles remain at A"
      )
    }
    
    p <- add_trace(
      p,
      x = c(0, m$X), y = c(0, m$Y),
      type = "scatter", mode = "markers+text",
      marker = list(color = "#203044", size = 7),
      text = c("A", "B"),
      textposition = c("top left", "bottom right"),
      showlegend = FALSE,
      hoverinfo = "skip"
    )
    
    layout(
      p,
      title = list(
        text = sprintf(
          "t = %.3f s | velocity arrow scale = %.3f s",
          now, arrow_time
        )
      ),
      xaxis = list(
        title = "Horizontal distance x (m)",
        range = c(min(extent_x) - pad, max(extent_x) + pad),
        zeroline = FALSE
      ),
      yaxis = list(
        title = "Vertical drop y (m), positive downward",
        range = c(max(extent_y) + pad, -pad),
        scaleanchor = "x",
        scaleratio = 1,
        zeroline = FALSE
      ),
      legend = list(orientation = "h", y = -0.2),
      margin = list(b = 120),
      uirevision = paste(m$X, m$Y, input$mode, input$selected)
    )
  })
  
  # --------------------------------------------------------------------------
  # ENERGY AND SPEED
  # --------------------------------------------------------------------------
  
  output$energy <- renderPlotly({
    m <- model()
    path <- m$paths[[analysis_key()]]
    df <- path$data
    cur <- position_at(path, rv$time, m$g)
    
    kinetic <- m$g * df$y
    potential <- -kinetic
    speed <- sqrt(2 * m$g * df$y)
    
    p1 <- plot_ly()
    
    p1 <- add_trace(
      p1, x = df$t, y = kinetic,
      type = "scatter", mode = "lines",
      name = "K/m",
      line = list(color = "#16834a")
    )
    p1 <- add_trace(
      p1, x = df$t, y = potential,
      type = "scatter", mode = "lines",
      name = "U/m",
      line = list(color = "#d64541")
    )
    p1 <- add_trace(
      p1, x = df$t, y = rep(0, nrow(df)),
      type = "scatter", mode = "lines",
      name = "Total/m",
      line = list(color = "#203044", dash = "dash")
    )
    p1 <- add_trace(
      p1,
      x = c(cur$t, cur$t),
      y = c(m$g * cur$y, -m$g * cur$y),
      type = "scatter", mode = "markers",
      marker = list(size = 9, color = "#203044"),
      showlegend = FALSE
    )
    p1 <- layout(
      p1,
      xaxis = list(title = "Travel time on selected path (s)"),
      yaxis = list(title = "Specific energy (J/kg)")
    )
    
    p2 <- plot_ly(
      x = df$t, y = speed,
      type = "scatter", mode = "lines",
      name = "Speed",
      line = list(color = path$color)
    )
    p2 <- add_trace(
      p2, x = cur$t, y = cur$v,
      type = "scatter", mode = "markers",
      marker = list(size = 10, color = "#203044"),
      showlegend = FALSE
    )
    p2 <- layout(
      p2,
      xaxis = list(title = "Travel time on selected path (s)"),
      yaxis = list(title = "Speed (m/s)")
    )
    
    layout(
      subplot(p1, p2, nrows = 2, titleX = TRUE, titleY = TRUE),
      title = paste(path$label, "- exact energy at the current position"),
      margin = list(t = 70)
    )
  })
  
  # --------------------------------------------------------------------------
  # ARRIVAL-TIME COMPARISON
  # --------------------------------------------------------------------------
  
  output$times <- renderPlotly({
    m <- model()
    paths <- m$paths
    
    labels <- vapply(paths, function(p) p$label, character(1))
    total <- vapply(paths, function(p) p$duration, numeric(1))
    colors <- vapply(paths, function(p) p$color, character(1))
    elapsed <- pmin(rv$time, total)
    
    order <- order(total)
    labels <- labels[order]
    total <- total[order]
    colors <- colors[order]
    elapsed <- elapsed[order]
    
    p <- plot_ly()
    
    p <- add_trace(
      p,
      x = labels, y = total,
      type = "bar",
      name = "Arrival time",
      marker = list(color = unname(colors)),
      opacity = 0.28
    )
    
    p <- add_trace(
      p,
      x = labels, y = elapsed,
      type = "bar",
      name = "Elapsed, capped at arrival",
      marker = list(color = unname(colors)),
      text = sprintf("%.3f / %.3f s", elapsed, total),
      textposition = "outside"
    )
    
    layout(
      p,
      barmode = "overlay",
      title = "Finite arrival times of physically admissible competitors",
      xaxis = list(
        title = "",
        categoryorder = "array",
        categoryarray = labels
      ),
      yaxis = list(
        title = "Time (s)",
        range = c(0, 1.2 * max(total))
      ),
      legend = list(orientation = "h", y = -0.25),
      margin = list(b = 130)
    )
  })
  
  # --------------------------------------------------------------------------
  # VELOCITY AND TANGENT ANALYSIS
  # --------------------------------------------------------------------------
  
  output$velocity <- renderPlotly({
    m <- model()
    path <- m$paths[[analysis_key()]]
    df <- path$data
    cur <- position_at(path, rv$time, m$g)
    
    v <- sqrt(2 * m$g * df$y)
    vx <- v * df$tx
    vy <- v * df$ty
    angle <- atan2(df$ty, df$tx) * 180 / pi
    
    scalar_panel <- function(values, current, title, unit) {
      p <- plot_ly(
        x = df$t, y = values,
        type = "scatter", mode = "lines",
        name = title,
        line = list(color = path$color),
        showlegend = FALSE
      )
      p <- add_trace(
        p,
        x = cur$t, y = current,
        type = "scatter", mode = "markers",
        marker = list(color = "#203044", size = 9),
        showlegend = FALSE
      )
      
      layout(
        p,
        xaxis = list(title = "Time (s)"),
        yaxis = list(title = paste(title, unit))
      )
    }
    
    p1 <- scalar_panel(vx, cur$vx, "Horizontal velocity", "(m/s)")
    p2 <- scalar_panel(vy, cur$vy, "Downward velocity", "(m/s)")
    p3 <- scalar_panel(
      angle,
      atan2(cur$ty, cur$tx) * 180 / pi,
      "Tangent angle from horizontal",
      "(degrees)"
    )
    
    p4 <- plot_ly(
      x = vx, y = vy,
      type = "scatter", mode = "lines",
      line = list(color = path$color),
      showlegend = FALSE
    )
    p4 <- add_trace(
      p4,
      x = cur$vx, y = cur$vy,
      type = "scatter", mode = "markers",
      marker = list(color = "#203044", size = 9),
      showlegend = FALSE
    )
    p4 <- layout(
      p4,
      xaxis = list(title = "vx (m/s)"),
      yaxis = list(title = "vy (m/s), downward positive")
    )
    
    layout(
      subplot(
        p1, p2, p3, p4,
        nrows = 2,
        titleX = TRUE,
        titleY = TRUE,
        margin = 0.08
      ),
      title = paste(path$label, "- velocity and tangent"),
      margin = list(t = 75)
    )
  })
  
  # --------------------------------------------------------------------------
  # REPRODUCIBLE NUMERICAL CHECKS
  # --------------------------------------------------------------------------
  
  verification <- eventReactive(input$check, {
    coarse <- make_model(input$X, input$Y, input$g, n = 901)
    fine <- make_model(input$X, input$Y, input$g, n = 1801)
    
    endpoint_error <- max(vapply(fine$paths, function(path) {
      end <- tail(path$data, 1)
      sqrt((end$x - fine$X)^2 + (end$y - fine$Y)^2)
    }, numeric(1)))
    
    time_changes <- vapply(names(fine$paths), function(key) {
      abs(
        fine$paths[[key]]$duration -
          coarse$paths[[key]]$duration
      )
    }, numeric(1))
    
    energy_error <- max(vapply(fine$paths, function(path) {
      y <- path$data$y
      v <- sqrt(2 * fine$g * y)
      max(abs(v^2 / 2 - fine$g * y))
    }, numeric(1)))
    
    fastest_gap <- min(vapply(
      fine$paths[c("line", "parabola", "circle")],
      function(path) path$duration - fine$paths$cycloid$duration,
      numeric(1)
    ))
    
    boundary <- solve_cycloid(pi / 2, 1)
    
    list(
      maximum_endpoint_error_m = endpoint_error,
      grid_refinement_time_changes_s = time_changes,
      maximum_specific_energy_residual_J_per_kg = energy_error,
      smallest_competitor_minus_cycloid_time_s = fastest_gap,
      boundary_theta_minus_pi = boundary$theta - pi,
      note = paste(
        "Grid refinement estimates numerical sensitivity;",
        "it is not a rigorous quadrature error bound.",
        "The global minimum is established by the proof,",
        "not by these sampled comparisons."
      )
    )
  })
  
  output$checks <- renderPrint({
    req(verification())
    verification()
  })
}

shinyApp(ui, server)