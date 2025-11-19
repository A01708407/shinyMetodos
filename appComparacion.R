# Metabolismo de fármacos: Euler, RK4 y RK45 (comparados con deSolve: euler, rk4, ode45)
# Patricio Barbosa A01708407, Pablo Torres A01713204

library(shiny)
library(ggplot2)
library(deSolve)


# Definimos los métodos numéricos, de acuerdo a sistemas con vectores


# Definimos nuestra función con el método de Euler para sistemas: y es vector (Xg, Xb, ...)
euler_sys <- function(f, t0, y0, h, n) {
  stopifnot(is.function(f), h > 0, n >= 1)
  t <- numeric(n + 1)
  m <- length(y0)
  Y <- matrix(NA_real_, nrow = n + 1, ncol = m)
  t[1] <- t0
  Y[1, ] <- y0
  for (k in 1:n) {
    Y[k + 1, ] <- Y[k, ] + h * f(t[k], Y[k, ])
    t[k + 1] <- t[k] + h
  }
  df <- data.frame(step = 0:n, t = t, Y)
  colnames(df)[3:(2 + m)] <- paste0("X", seq_len(m))
  df
}

# Función del método RK4 para sistemas
rk4_sys <- function(f, t0, y0, h, n) {
  stopifnot(is.function(f), h > 0, n >= 1)
  t <- numeric(n + 1)
  m <- length(y0)
  Y <- matrix(NA_real_, nrow = n + 1, ncol = m)
  t[1] <- t0
  Y[1, ] <- y0
  for (k in 1:n) {
    tk <- t[k]
    yk <- Y[k, ]
    k1 <- f(tk,        yk)
    k2 <- f(tk + h/2,  yk + h * k1 / 2)
    k3 <- f(tk + h/2,  yk + h * k2 / 2)
    k4 <- f(tk + h,    yk + h * k3)
    Y[k + 1, ] <- yk + h * (k1 + 2*k2 + 2*k3 + k4) / 6
    t[k + 1] <- tk + h
  }
  df <- data.frame(step = 0:n, t = t, Y)
  colnames(df)[3:(2 + m)] <- paste0("X", seq_len(m))
  df
}

# Definimos la función para realizar Dormand–Prince RK45 adaptativo (4(5)), para vectores
rk45_dp_sys <- function(f, t0, y0, tf,
                        h0 = 0.1, tol = 1e-6,
                        h_min = 1e-6, h_max = 1,
                        max_steps = 1e5) {
  stopifnot(is.function(f), h0 > 0, tol > 0)
  
  # Coeficientes clásicos de Dormand–Prince
  c2 <- 1/5
  c3 <- 3/10
  c4 <- 4/5
  c5 <- 8/9
  c6 <- 1
  c7 <- 1
  
  a21 <- 1/5
  
  a31 <- 3/40;      a32 <- 9/40
  
  a41 <- 44/45;     a42 <- -56/15;      a43 <- 32/9
  
  a51 <- 19372/6561; a52 <- -25360/2187; a53 <- 64448/6561; a54 <- -212/729
  
  a61 <- 9017/3168; a62 <- -355/33; a63 <- 46732/5247; a64 <- 49/176; a65 <- -5103/18656
  
  a71 <- 35/384;    a72 <- 0;           a73 <- 500/1113
  a74 <- 125/192;   a75 <- -2187/6784;  a76 <- 11/84
  
  # Pesos quinto orden
  b1 <- 35/384; b2 <- 0; b3 <- 500/1113; b4 <- 125/192
  b5 <- -2187/6784; b6 <- 11/84; b7 <- 0
  
  # Pesos embebidos cuarto orden
  b1s <- 5179/57600; b2s <- 0; b3s <- 7571/16695; b4s <- 393/640
  b5s <- -92097/339200; b6s <- 187/2100; b7s <- 1/40
  
  t <- t0
  y <- as.numeric(y0)
  h <- h0
  
  ts <- c(t)
  Ys <- matrix(y, nrow = 1)
  #Utilizamos un ciclo para encontrar k_n
  steps <- 0
  while (t < tf && steps < max_steps) {
    if (t + h > tf) h <- tf - t
    
    k1 <- f(t,                 y)
    k2 <- f(t + c2*h,          y + h*(a21*k1))
    k3 <- f(t + c3*h,          y + h*(a31*k1 + a32*k2))
    k4 <- f(t + c4*h,          y + h*(a41*k1 + a42*k2 + a43*k3))
    k5 <- f(t + c5*h,          y + h*(a51*k1 + a52*k2 + a53*k3 + a54*k4))
    k6 <- f(t + c6*h,          y + h*(a61*k1 + a62*k2 + a63*k3 + a64*k4 + a65*k5))
    k7 <- f(t + c7*h,          y + h*(a71*k1 + a72*k2 + a73*k3 + a74*k4 + a75*k5 + a76*k6))
    
    y5 <- y + h * (b1*k1 + b2*k2 + b3*k3 + b4*k4 + b5*k5 + b6*k6 + b7*k7)   # orden 5
    y4 <- y + h * (b1s*k1 + b2s*k2 + b3s*k3 + b4s*k4 + b5s*k5 + b6s*k6 + b7s*k7) # orden 4
    
    err <- abs(y5 - y4)
    err_norm <- max(err)
    
    if (err_norm <= tol || h <= h_min*1.01) {
      # aceptamos paso
      t <- t + h
      y <- y5
      ts <- c(ts, t)
      Ys <- rbind(Ys, y)
    }
    
    # control de paso
    safety <- 0.9
    if (err_norm == 0) {
      factor <- 2
    } else {
      factor <- safety * (tol / err_norm)^(1/5)
      factor <- max(0.2, min(5, factor))
    }
    h <- h * factor
    h <- min(max(h, h_min), h_max)
    
    steps <- steps + 1
  }
  
  df <- data.frame(step = 0:(nrow(Ys) - 1), t = ts, Ys)
  colnames(df)[3:ncol(df)] <- paste0("X", seq_len(ncol(Ys)))
  df
}

# Modelo del metabolismo de fármacos
# Estado: y = c(Xg, Xb)
# a: fracción/min liberada del intestino
# k: fracción/min metabolizada en sangre

# definimos la función
metab_fun <- function(a, k) {
  function(t, y) {
    Xg <- y[1]
    Xb <- y[2]
    dXg <- -a * Xg
    dXb <-  a * Xg - k * Xb
    c(dXg, dXb)
  }
}

# Versión para deSolve (misma EDO, firma distinta)
metab_fun_deSolve <- function(t, state, parms) {
  with(as.list(c(state, parms)), {
    dXg <- -a * Xg
    dXb <-  a * Xg - k * Xb
    list(c(dXg, dXb))
  })
}
# Diseñamos el UI de nuestra app

ui <- fluidPage(
  titlePanel("Metabolismo de fármacos: Euler, RK4 y RK45"),
  sidebarLayout(
    sidebarPanel(
      numericInput("Xg0", "Xg0 (mg, intestino)", value = 400, min = 0),
      numericInput("Xb0", "Xb0 (mg, sangre)", value = 0, min = 0),
      numericInput("a", "a (fracción/min liberación)", value = 0.03, min = 0),
      numericInput("k", "k (fracción/min metabolismo)", value = 0.02, min = 0),
      numericInput("tmax", "Tiempo final (min)", value = 360, min = 1),
      numericInput("h_in", "Paso h (para Euler/RK4/deSolve)",
                   value = 1, min = 0.01, step = 0.5),
      numericInput("n_in", "Número de pasos (Euler/RK4)",
                   value = 360, min = 1, step = 1),
      selectInput("method", "Método propio a visualizar:", choices = c(
        "Euler" = "euler",
        "RK4"   = "rk4",
        "RK45 (Dormand–Prince adaptativo)" = "rk45"
      )),
      numericInput("tol", "Tolerancia RK45", value = 1e-6,
                   min = 1e-10, step = 1e-6),
      actionButton("run", "Calcular")
    ),
    mainPanel(
      tabsetPanel(
        tabPanel("Gráfica Xg y Xb", plotOutput("plot_main", height = "380px")),
        tabPanel("Tabla solución método propio", tableOutput("tabla")),
        tabPanel("Comparativa métodos (propios vs deSolve)",
                 plotOutput("plot_comp", height = "420px")),
        #  Pestaña de la explicación 
        tabPanel("Explicación",
                 h4("Qué hace esta app?"),
                 p("Simula el metabolismo de un fármaco con un modelo de dos compartimentos:"),
                 tags$ul(
                   tags$li(strong("Xg:"), " cantidad en el intestino (compartimento 1)."),
                   tags$li(strong("Xb:"), " cantidad en la sangre (compartimento 2)."),
                   tags$li(strong("a:"), " tasa de liberación desde el intestino (fracción por minuto)."),
                   tags$li(strong("k:"), " tasa de eliminación/metabolismo en sangre (fracción por minuto).")
                 ),
                 h4("Métodos numéricos implementados"),
                 tags$ul(
                   tags$li(strong("Euler:"), " método explícito de primer orden aplicado al sistema (paso fijo)."),
                   tags$li(strong("RK4:"), " método de Runge–Kutta de cuarto orden (paso fijo)."),
                   tags$li(strong("RK45:"), " Dormand–Prince adaptativo implementado para sistemas (control de paso)."),
                   tags$li(strong("deSolve:"), " se usa como referencia con métodos 'euler', 'rk4' y 'ode45' para comparar.")
                 ),
                 h4("Cómo usar la app"),
                 tags$ol(
                   tags$li("Ajusta los parámetros Xg0, Xb0, a y k en el panel izquierdo."),
                   tags$li("Elige el tiempo final (tmax), paso (h_in) y número de pasos (n_in)."),
                   tags$li("Selecciona qué método propio quieres visualizar (Euler, RK4 o RK45)."),
                   tags$li("Pulsa 'Calcular'. Usa la pestaña 'Comparativa' para ver todas las soluciones juntas y comparar con deSolve.")
                 ),
                 h4("Interpretación rápida"),
                 p("En la pestaña 'Comparativa' se muestra Xb (sangre) calculada por cada método. Observa la coincidencia entre tus métodos 'propios' y las soluciones de deSolve (especialmente RK45/ode45)."),
                 
        )
      )
    )
  )
)

# Una vez diseñada la app tenemos que programar el Server
server <- function(input, output, session) {
  
  # Datos del modelo con el método elegido (solo propios)
  datos_propios <- eventReactive(input$run, {
    a <- input$a
    k <- input$k
    Xg0 <- input$Xg0
    Xb0 <- input$Xb0
    t0 <- 0
    h  <- input$h_in
    n  <- input$n_in
    tf <- input$tmax
    
    f <- metab_fun(a, k)
    y0 <- c(Xg0, Xb0)
    # debemos asegurarnos de que los valores sean positivos
    validate(
      need(h > 0, "El paso h debe ser > 0"),
      need(n >= 1, "n debe ser ≥ 1")
    )
    # seleccionamos el método
    if (input$method == "euler") {
      df <- euler_sys(f, t0, y0, h, n)
    } else if (input$method == "rk4") {
      df <- rk4_sys(f, t0, y0, h, n)
    } else {
      df <- rk45_dp_sys(f, t0, y0, tf, h0 = h, tol = input$tol)
    }
    
    colnames(df)[3:4] <- c("Xg", "Xb")
    df
  })
  
  # Gráfica principal Xg y Xb (método propio)
  output$plot_main <- renderPlot({
    df <- datos_propios()
    req(df)
    # graficamos el método de acuerdo a lo que fue seleccionado
    ggplot(df, aes(x = t)) +
      geom_line(aes(y = Xg, colour = "Xg (intestino)"), size = 1) +
      geom_line(aes(y = Xb, colour = "Xb (sangre)"),    size = 1) +
      labs(title = paste("Método propio:", input$method),
           x = "Tiempo (min)",
           y = "Cantidad (mg)",
           colour = "Variable") +
      theme_minimal()
  })
  
  # Mostramos la tabla de resultados
  output$tabla <- renderTable({
    datos_propios()
  })
  
  #  Comparativa métodos propios (con las funciones de Euler, RK4 y RKD45) vs deSolve 
  output$plot_comp <- renderPlot({
    a <- input$a
    k <- input$k
    Xg0 <- input$Xg0
    Xb0 <- input$Xb0
    t0 <- 0
    h  <- input$h_in
    n  <- input$n_in
    tf <- input$tmax
    
    f  <- metab_fun(a, k)
    y0 <- c(Xg0, Xb0)
    
    # tiempos para deSolve
    times <- seq(t0, tf, by = h)
    parms <- c(a = a, k = k)
    init  <- c(Xg = Xg0, Xb = Xb0)
    
    # Métodos propios 
    # Método de Euler
    df_euler <- euler_sys(f, t0, y0, h, n)
    colnames(df_euler)[3:4] <- c("Xg", "Xb")
    df_euler$metodo <- "Euler (propio)"
    
    # Método RK4
    df_rk4   <- rk4_sys(f, t0, y0, h, n)
    colnames(df_rk4)[3:4] <- c("Xg", "Xb")
    df_rk4$metodo <- "RK4 (propio)"
    
    # Método RKD45
    df_rk45  <- rk45_dp_sys(f, t0, y0, tf, h0 = h, tol = input$tol)
    colnames(df_rk45)[3:4] <- c("Xg", "Xb")
    df_rk45$metodo <- "RK45 DP (propio)"
    
    # Solución con deSolve 
    # Euler
    out_euler <- ode(y = init, times = times,
                     func = metab_fun_deSolve, parms = parms,
                     method = "euler")
    df_de_euler <- data.frame(
      t = out_euler[, "time"],
      Xg = out_euler[, "Xg"],
      Xb = out_euler[, "Xb"],
      metodo = "Euler (deSolve)"
    )
    # RK4
    out_rk4 <- ode(y = init, times = times,
                   func = metab_fun_deSolve, parms = parms,
                   method = "rk4")
    df_de_rk4 <- data.frame(
      t = out_rk4[, "time"],
      Xg = out_rk4[, "Xg"],
      Xb = out_rk4[, "Xb"],
      metodo = "RK4 (deSolve)"
    )
    # RKD45
    out_ode45 <- ode(y = init, times = times,
                     func = metab_fun_deSolve, parms = parms,
                     method = "ode45")
    df_de_rk45 <- data.frame(
      t = out_ode45[, "time"],
      Xg = out_ode45[, "Xg"],
      Xb = out_ode45[, "Xb"],
      metodo = "RK45 DP (deSolve/ode45)"
    )
    
    # juntar todos los métodos (Xb) 
    df_all <- rbind(
      transform(df_euler   [, c("t", "Xb", "metodo")], var = "Xb"),
      transform(df_rk4     [, c("t", "Xb", "metodo")], var = "Xb"),
      transform(df_rk45    [, c("t", "Xb", "metodo")], var = "Xb"),
      transform(df_de_euler[, c("t", "Xb", "metodo")], var = "Xb"),
      transform(df_de_rk4  [, c("t", "Xb", "metodo")], var = "Xb"),
      transform(df_de_rk45 [, c("t", "Xb", "metodo")], var = "Xb")
    )
    # graficamos el el flujo de Xb con respecto al tiempo comparando as soluciones de los métodos propios con el desolve 
    ggplot(df_all, aes(x = t, y = Xb, colour = metodo)) +
      geom_line() +
      labs(title = "Comparativa en Xb (sangre): métodos propios vs deSolve",
           x = "Tiempo (min)",
           y = "Cantidad de fármaco en sangre (mg)",
           colour = "Método") +
      theme_minimal()
  })
}

shinyApp(ui = ui, server = server)