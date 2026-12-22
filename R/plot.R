# Plots of cond_maha and maha objects ----

#' Plot the variables from the results of the cond_maha function.
#'
#' @export
#' @param x The results of the cond_maha function.
#' @param ... Not used.
#' @param p_tail The proportion of the tail to shade
#' @param family Font family.
#' @param score_digits Number of decimal places shown in the score labels. By
#'   default, 0 if every standard deviation in `sigma` is at least 10 (e.g.,
#'   index scores or T scores), and 2 otherwise (e.g., z-scores).
#' @importFrom rlang .data
#' @return A ggplot2-object
plot.cond_maha <- function(x,
                           ...,
                           p_tail = 0,
                           family = "sans",
                           score_digits = ifelse(min(x$sigma) >= 10, 0, 2)) {
  if (length(unique(x$d_score$id)) > 1)
    stop("Can only plot one case at a time")

  break_width <- max(x$sigma)
  break_min <- min(x$mu - 10 * x$sigma)
  break_max <- max(x$mu + 10 * x$sigma)
  minor_break_width <- ifelse(break_width %% 3 == 0,
                              break_width / 3,
                              break_width / 2)
  major_breaks <- seq(break_min, break_max, break_width)
  minor_breaks <- seq(break_min, break_max, minor_break_width)

  label_independent <- paste0(
    "list(Independent~italic(d[M])==\"",
    formatC(x$dM_ind,
            digits = 2,
            format = "f"),
    "\",italic(p)==\"",
    proportion_round(x$dM_ind_p),
    "\")"
  )


  label_dependent <- paste0(
    "list(Dependent~italic(d[M])==\"",
    formatC(x$dM_dep,
            digits = 2,
            format = "f"),
    "\",italic(p)==\"",
    proportion_round(x$dM_dep_p),
    "\")"
  )

  x$d_score %>%
    dplyr::mutate(
      SD = ifelse(
        test = is.na(.data$zSEE),
        yes = .data$sigma,
        no = .data$zSEE * .data$sigma
      ),
      yhat = ifelse(is.na(.data$Predicted), .data$mu, .data$Predicted),
      id = factor(.data$id),
      Role = factor(
        .data$Role,
        levels = c("Independent", "Dependent"),
        labels = c(label_independent, label_dependent)
      )
    ) %>%
    ggplot2::ggplot(ggplot2::aes(
      x = .data$Variable,
      y = .data$Score,
      fill = .data$Role
    )) +
    ggplot2::facet_grid(
      cols = ggplot2::vars(!!quote(Role)),
      scales = "free",
      space = "free",
      labeller = ggplot2::label_parsed
    ) +
    ggnormalviolin::geom_normalviolin(
      mapping = ggplot2::aes(
        mu = .data$yhat,
        sigma = .data$SD,
        face_right = .data$Role == label_dependent,
        face_left = .data$Role != label_dependent
      ),
      p_tail = p_tail,
      fill = "gray68",
      width = 0.85
    ) +
    ggnormalviolin::geom_normalviolin(
      mapping = ggplot2::aes(
        mu = .data$mu,
        sigma = .data$sigma,
        face_right = .data$Role != label_dependent
      ),
      fill = "gray88",
      width = 0.85,
      p_tail = p_tail
    ) +
    ggplot2::geom_point(mapping = ggplot2::aes(color = .data$id)) +
    ggplot2::geom_text(
      mapping = ggplot2::aes(
        label = formatC(.data$Score, score_digits, format = "f"),
        color = .data$id
      ),
      vjust = -0.5,
      family = family
    ) +
    ggplot2::geom_text(
      mapping = ggplot2::aes(
        color = .data$id,
        label = dplyr::if_else(
          .data$Role == label_independent,
          "",
          paste0("italic(c*p)=='",
                 proportion_round(.data$cp),
                 "'")
        )
      ),
      vjust = 2.3,
      size = 3,
      parse = TRUE,
      family = family
    ) +
    ggplot2::geom_text(
      mapping = ggplot2::aes(
        color = .data$id,
        label = paste0("italic(phantom(c)*p)=='",
                       proportion_round(.data$p),
                       "'")
      ),
      vjust = 1.3,
      size = 3,
      parse = TRUE,
      family = family
    ) +
    ggplot2::scale_y_continuous("Scores",
                                breaks = major_breaks,
                                minor_breaks = minor_breaks) +
    ggplot2::scale_x_discrete(NULL,
                              expand = ggplot2::expansion(add = 1)) +
    ggplot2::labs(title = bquote(list(
      Conditional ~ Mahalanobis ~ Distance ~ (italic(d[CM])) == .(formatC(
        x$dCM,
        digits = 2,
        format = "f"
      )),
      italic(p) == .(proportion_round(x$dCM_p))
    )),
    caption = expression(
      list(
        italic(p) == "Population proportion",
        italic(c * p) == "Conditional proportion",
        italic(d[M]) == "Mahalanobis Distance"
      )
    )) +
    ggplot2::theme_light(base_family = family) +
    ggplot2::theme(legend.position = "none") +
    ggplot2::scale_color_grey()
}

#' Plot objects of the maha class (i.e, the results of the cond_maha function
#' using dependent variables only).
#'
#' @export
#' @param x The results of the cond_maha function.
#' @param ... Not used.
#' @param p_tail Proportion in violin tail (defaults to 0).
#' @param family Font family.
#' @param score_digits Number of decimal places shown in the score labels. By
#'   default, 0 if every standard deviation in `sigma` is at least 10 (e.g.,
#'   index scores or T scores), and 2 otherwise (e.g., z-scores).
#' @importFrom rlang .data
#' @return A ggplot2-object
plot.maha <- function(x,
                      ...,
                      p_tail = 0,
                      family = "sans",
                      score_digits = ifelse(min(x$sigma) >= 10, 0, 2)) {
  if (nrow(x$d_dep) > 1)
    stop("Can only plot one case at a time")

  break_width <- max(x$sigma)
  break_min <- min(x$mu - 10 * x$sigma)
  break_max <- max(x$mu + 10 * x$sigma)
  minor_break_width <- ifelse(break_width %% 3 == 0,
                              break_width / 3,
                              break_width / 2)
  major_breaks <- seq(break_min, break_max, break_width)
  minor_breaks <- seq(break_min, break_max, minor_break_width)

  d_stats <-
    tibble::tibble(Variable = x$v_dep,
                   mu = x$mu,
                   sigma = x$sigma)

  x$d_dep %>%
    tibble::rownames_to_column("id") %>%
    dplyr::mutate(id = factor(.data$id)) %>%
    tidyr::pivot_longer(-"id",
                        names_to = "Variable",
                        values_to = "Score") %>%
    dplyr::left_join(d_stats, by = "Variable") %>%
    dplyr::mutate(
      z = (.data$Score - .data$mu) / .data$sigma,
      z_p = stats::pnorm(.data$z),
      in_tail = .data$z_p < p_tail / 2 |
        .data$z_p > (1 - p_tail / 2)
    ) %>%
    ggplot2::ggplot(ggplot2::aes(.data$Variable, .data$Score)) +
    ggnormalviolin::geom_normalviolin(
      data = d_stats,
      ggplot2::aes(
        x = .data$Variable,
        mu = .data$mu,
        sigma = .data$sigma
      ),
      inherit.aes = FALSE,
      fill = "gray65",
      p_tail = p_tail
    ) +
    ggplot2::geom_point(mapping = ggplot2::aes(shape = .data$in_tail)) +
    ggplot2::geom_text(
      mapping = ggplot2::aes(
        label = formatC(.data$Score, score_digits, format = "f"),
        color = .data$id
      ),
      vjust = -0.5,
      family = family
    ) +
    ggplot2::geom_text(
      mapping = ggplot2::aes(label = paste0(
        "italic(p)=='",
        proportion_round(.data$z_p),
        "'"
      )),
      vjust = 1.3,
      size = 3,
      parse = TRUE,
      family = family
    ) +
    ggplot2::theme_minimal(base_family = family) +
    ggplot2::theme(legend.position = "none") +
    ggplot2::scale_color_grey() +
    ggplot2::scale_shape_manual(values = c(16, 0)) +
    ggplot2::scale_y_continuous("Scores",
                                breaks = major_breaks,
                                minor_breaks = minor_breaks) +
    ggplot2::scale_x_discrete(NULL,
                              expand = ggplot2::expansion(add = 1)) +
    ggplot2::labs(title = bquote(list(
      Mahalanobis~Distance == .(formatC(x$dM_dep, 2, format = "f")),
      italic(p) == .(proportion_round(x$dM_dep_p))
    )),
    caption = expression(list(italic(p) == "Population proportion")))
}
